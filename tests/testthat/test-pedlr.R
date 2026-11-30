# pedlr(): against kinidx() and patidx() where they apply, against
# enumeration of every allele each person may carry, against pedprobr
# (ref/ped.txt), and its refusals.

frq <- data.frame(
  locus = rep(c("A", "B"), c(4, 3)),
  allele = c(10, 11, 12, 13, 7, 8, 9),
  freq = c(0.1, 0.2, 0.3, 0.4, 0.25, 0.5, 0.25),
  stringsAsFactors = FALSE
)
gt <- function(id, a1, a2) {
  data.frame(
    id = rep(id, each = 2),
    locus = rep(c("A", "B"), length(id)),
    a1 = a1,
    a2 = a2,
    stringsAsFactors = FALSE
  )
}
mat <- function(g, who) {
  g <- g[g$id == who, ]
  cbind(g$a1, g$a2)
}
fq <- function(g) {
  # the frequencies of g's alleles, two per locus, for kinidx()
  p <- stats::setNames(frq$freq, paste(frq$locus, frq$allele))
  cbind(p[paste(g$locus, g$a1)], p[paste(g$locus, g$a2)])
}

test_that("pedlr() equals kinidx() for parents, siblings, halves, cousins", {
  g <- gt(c("x", "y"), c(10, 7, 11, 7), c(12, 8, 12, 9))
  f1 <- fq(g[g$id == "x", ])
  peds <- list(
    parent = data.frame(
      id = c("x", "y", "m"),
      fid = c(NA, "x", NA),
      mid = c(NA, "m", NA),
      stringsAsFactors = FALSE
    ),
    sibling = data.frame(
      id = c("f", "m", "x", "y"),
      fid = c(NA, NA, "f", "f"),
      mid = c(NA, NA, "m", "m"),
      stringsAsFactors = FALSE
    ),
    half = data.frame(
      id = c("f", "m1", "m2", "x", "y"),
      fid = c(NA, NA, NA, "f", "f"),
      mid = c(NA, NA, NA, "m1", "m2"),
      stringsAsFactors = FALSE
    ),
    cousin = data.frame(
      id = c("gf", "gm", "a", "b", "sa", "sb", "x", "y"),
      fid = c(NA, NA, "gf", "gf", NA, NA, "a", "sb"),
      mid = c(NA, NA, "gm", "gm", NA, NA, "sa", "b"),
      stringsAsFactors = FALSE
    )
  )
  for (rel in names(peds)) {
    r <- pedlr(peds[[rel]], g, frq)
    k <- kinidx(mat(g, "x"), mat(g, "y"), f1, rel = rel)
    expect_equal(r$locus$lr, k$locus$idx, tolerance = 1e-13, info = rel)
    expect_equal(r$log10lr, k$log10idx, tolerance = 1e-13, info = rel)
  }
})

test_that("pedlr() equals patidx() for a trio", {
  g <- gt(c("c", "m", "af"), c(11, 7, 10, 7, 12, 8), c(12, 9, 11, 8, 13, 9))
  trio <- data.frame(
    id = c("af", "m", "c"),
    fid = c(NA, NA, "af"),
    mid = c(NA, NA, "m"),
    stringsAsFactors = FALSE
  )
  alt <- data.frame(
    id = c("af", "m", "c", "u"),
    fid = c(NA, NA, "u", NA),
    mid = c(NA, NA, "m", NA),
    stringsAsFactors = FALSE
  )
  r <- pedlr(trio, g, frq, alt)
  k <- patidx(
    mat(g, "c"),
    mat(g, "af"),
    fq(g[g$id == "c", ]),
    mother = mat(g, "m")
  )
  expect_equal(r$locus$lr, k$locus$idx, tolerance = 1e-13)
  # the paternal allele is 12 at A (0.5 / 0.3) and 9 at B (0.5 / 0.25)
  expect_equal(r$locus$lr, c(0.5 / 0.3, 0.5 / 0.25), tolerance = 1e-13)
})

# every allele pair of every person, founders from p, children from a
# parent's allele (probability 1/2) passed through the mutation matrix m
brute <- function(ped, typed, p, m) {
  n <- nrow(ped)
  k <- length(p)
  fa <- match(ped$fid, ped$id)
  mo <- match(ped$mid, ped$id)
  grid <- as.matrix(expand.grid(rep(list(seq_len(k)), 2 * n)))
  tot <- 0
  for (r in seq_len(nrow(grid))) {
    a <- grid[r, ]
    pr <- 1
    for (i in seq_len(n)) {
      x <- a[2 * i - 1]
      y <- a[2 * i]
      g <- typed[[ped$id[i]]]
      if (
        !is.null(g) &&
          !setequal(c(x, y), g) ||
          (!is.null(g) && (x == y) != (g[1] == g[2]))
      ) {
        pr <- 0
        break
      }
      if (is.na(fa[i])) {
        pr <- pr * p[x] * p[y]
      } else {
        pr <- pr *
          0.5 *
          (m[a[2 * fa[i] - 1], x] + m[a[2 * fa[i]], x]) *
          0.5 *
          (m[a[2 * mo[i] - 1], y] + m[a[2 * mo[i]], y])
      }
    }
    tot <- tot + pr
  }
  tot
}

test_that("pedlr() equals the enumeration of every allele, with mutation", {
  p <- c(0.2, 0.3, 0.5)
  f3 <- data.frame(locus = "L", allele = c(14, 15, 16), freq = p,
                   stringsAsFactors = FALSE)
  ped <- data.frame(
    id = c("g", "h", "p", "s", "c"),
    fid = c(NA, NA, "g", NA, "p"),
    mid = c(NA, NA, "h", NA, "s"),
    stringsAsFactors = FALSE
  )
  geno <- data.frame(
    id = c("g", "c"),
    locus = "L",
    a1 = c(14, 16),
    a2 = c(15, 16),
    stringsAsFactors = FALSE
  )
  w <- 0.4^abs(outer(14:16, 14:16, "-"))
  diag(w) <- 0
  for (mod in c("equal", "step")) {
    m <- if (mod == "equal") matrix(0.01 / 2, 3, 3) else 0.01 * w / rowSums(w)
    diag(m) <- 0.99
    r <- pedlr(ped, geno, f3, mut = mod, rate = 0.01, range = 0.4)
    want <- brute(ped, list(g = c(1, 2), c = c(3, 3)), p, m)
    expect_equal(10^r$locus$l1, want, tolerance = 1e-12, info = mod)
    expect_equal(
      10^r$locus$l2,
      2 * 0.2 * 0.3 * 0.25,
      tolerance = 1e-13,
      info = mod
    )
  }
  # a father 14/15 cannot have a child 16/16 without mutation
  pc <- data.frame(
    id = c("g", "s", "c"),
    fid = c(NA, NA, "g"),
    mid = c(NA, NA, "s"),
    stringsAsFactors = FALSE
  )
  expect_identical(pedlr(pc, geno, f3)$lr, 0)
  expect_gt(pedlr(pc, geno, f3, mut = "equal")$lr, 0)
})

test_that("pedlr() agrees with pedprobr's likelihoods", {
  # pedprobr's likelihood() of each pedigree (pedtools, pedmut mutation
  # models), stored in ref/ped.txt by dev/ref/ped.R (versions named there)
  ref <- refget("ped")
  for (k in setdiff(names(ref), "pkgs")) {
    x <- ref[[k]]
    geno <- data.frame(
      id = x$geno$id,
      locus = "L",
      a1 = x$geno$a1,
      a2 = x$geno$a2,
      stringsAsFactors = FALSE
    )
    freq <- data.frame(locus = "L", allele = x$freq$allele, freq = x$freq$freq,
                       stringsAsFactors = FALSE)
    r <- pedlr(x$ped, geno, freq, mut = x$mut, rate = x$rate, range = x$range)
    expect_equal(10^r$locus$l1, x$lik, tolerance = 1e-12, info = k)
  }
})

test_that("pedlr() takes sex-specific rates and lumps the alleles not listed", {
  ped <- data.frame(
    id = c("f", "m", "c"),
    fid = c(NA, NA, "f"),
    mid = c(NA, NA, "m"),
    stringsAsFactors = FALSE
  )
  geno <- data.frame(
    id = c("f", "m", "c"),
    locus = "L",
    a1 = c(1, 3, 2),
    a2 = c(1, 3, 3),
    stringsAsFactors = FALSE
  )
  fr <- data.frame(locus = "L", allele = 1:3, freq = c(0.2, 0.3, 0.4),
                   stringsAsFactors = FALSE)
  # the father's 1 mutates (paternal rate 0.02, split over 2, 3 and the
  # rest) to 2 while the mother passes 3, or to 3 while her 3 mutates to 2
  # (maternal rate 0.004)
  r <- pedlr(ped, geno, fr, mut = "equal", rate = c(0.004, 0.02))
  want <- (0.02 / 3) * ((1 - 0.004) + 0.004 / 3) / (2 * 0.3 * 0.4)
  expect_equal(r$locus$lr, want, tolerance = 1e-13)
  # without mutation the rest changes nothing
  expect_identical(pedlr(ped, geno[c(1, 3), ], fr)$lr, 0)
})

test_that("pedlr() prints and refuses bad input", {
  ped <- data.frame(id = c("f", "c"), fid = c(NA, "f"), mid = c(NA, "m"),
                    stringsAsFactors = FALSE)
  ok <- data.frame(
    id = c("f", "m", "c"),
    fid = c(NA, NA, "f"),
    mid = c(NA, NA, "m"),
    stringsAsFactors = FALSE
  )
  geno <- data.frame(id = c("f", "c"), locus = "L", a1 = c(1, 1), a2 = c(2, 3),
                     stringsAsFactors = FALSE)
  fr <- data.frame(locus = "L", allele = 1:3, freq = c(0.2, 0.3, 0.5),
                   stringsAsFactors = FALSE)
  expect_output(print(pedlr(ok, geno, fr)), "pedlr: 1 markers")
  cyc <- data.frame(
    id = c("a", "b", "c"),
    fid = c(NA, "c", "b"),
    mid = c(NA, "a", "a"),
    stringsAsFactors = FALSE
  )
  errs(
    "pedlr",
    list(
      list(
        "data frame with columns id, fid and mid",
        ped = list(1),
        geno = geno,
        freq = fr
      ),
      list("columns id, locus, a1 and a2", ped = ok, geno = 1, freq = fr),
      list(
        "columns locus, allele and freq",
        ped = ok,
        geno = geno,
        freq = fr[1:2]
      ),
      list(
        "must be numbers",
        ped = ok,
        geno = geno,
        freq = transform(fr, freq = "a")
      ),
      list(
        "one of none, equal, step",
        ped = ok,
        geno = geno,
        freq = fr,
        mut = "x"
      ),
      list(
        "one or two numbers from 0 to 1",
        ped = ok,
        geno = geno,
        freq = fr,
        mut = "equal",
        rate = 2
      ),
      list(
        "strictly between 0 and 1",
        ped = ok,
        geno = geno,
        freq = fr,
        range = 1
      ),
      list("mother m of c is not in `ped`", ped = ped, geno = geno, freq = fr),
      list(
        "one parent",
        ped = transform(ok, mid = c(NA, NA, NA)),
        geno = geno,
        freq = fr
      ),
      list(
        "cycle",
        ped = cyc,
        geno = data.frame(id = "a", locus = "L", a1 = 1, a2 = 1,
                          stringsAsFactors = FALSE),
        freq = fr
      ),
      list(
        "both a father and a mother",
        ped = data.frame(
          id = c("a", "b", "c", "d"),
          fid = c(NA, NA, "a", "c"),
          mid = c(NA, NA, "b", "a"),
          stringsAsFactors = FALSE
        ),
        geno = geno[0, ],
        freq = fr
      ),
      list("twice", ped = rbind(ok, ok[1, ]), geno = geno, freq = fr),
      list(
        "not in `ped`",
        ped = ok,
        geno = transform(geno, id = c("f", "z")),
        freq = fr
      ),
      list(
        "does not list",
        ped = ok,
        geno = transform(geno, a2 = c(2, 9)),
        freq = fr
      ),
      list(
        "sum to more than 1",
        ped = ok,
        geno = geno,
        freq = transform(fr, freq = c(0.5, 0.5, 0.5))
      ),
      list(
        "needs frequencies that sum to 1",
        ped = ok,
        geno = geno,
        freq = fr[1:2, ],
        mut = "step"
      ),
      list(
        "whole-number alleles",
        ped = ok,
        geno = geno,
        freq = transform(fr, allele = c("1", "2", "x")),
        mut = "step"
      ),
      list(
        "one allele of two",
        ped = ok,
        geno = transform(geno, a2 = c(NA, 3)),
        freq = fr
      ),
      list("must type someone", ped = ok, geno = geno[0, ], freq = fr)
    )
  )
})

test_that("pedlr() refuses each malformed table in its own words", {
  ok <- data.frame(id = c("f", "m", "c"), fid = c(NA, NA, "f"),
                   mid = c(NA, NA, "m"), stringsAsFactors = FALSE)
  geno <- data.frame(id = c("f", "c"), locus = "L", a1 = c(1, 1),
                     a2 = c(2, 3), stringsAsFactors = FALSE)
  fr <- data.frame(locus = "L", allele = 1:3, freq = c(0.2, 0.3, 0.5),
                   stringsAsFactors = FALSE)
  ef <- function(call, msg) expect_error(call, msg, fixed = TRUE)
  ef(pedlr(transform(ok, id = c("f", NA, "c")), geno, fr),
     "pedlr: `ped` has an id that is missing.")
  ef(pedlr(transform(ok, mid = c(NA, NA, "f")), geno, fr),
     "pedlr: `ped`: c has one person as father and mother.")
  ef(pedlr(ok, transform(geno, id = c(NA, "c")), fr),
     "pedlr: `geno` has a missing id or locus.")
  ef(pedlr(ok, rbind(geno, geno[1, ]), fr),
     "pedlr: `geno` gives f twice at locus L.")
  ef(pedlr(ok, geno, fr, alt = data.frame(id = c("f", "x"), fid = NA,
                                          mid = NA, stringsAsFactors = FALSE)),
     "pedlr: `geno`: the id c is not in `alt`.")
  ef(pedlr(ok, geno, transform(fr, locus = c("L", NA, "L"))),
     "pedlr: `freq` has a missing locus or allele.")
  ef(pedlr(ok, geno, transform(fr, freq = c(0, 0.3, 0.5))),
     "pedlr: `freq` must hold frequencies above 0 and at most 1.")
  ef(pedlr(ok, geno, rbind(fr, fr[1, ])),
     "pedlr: `freq` lists the allele 1 twice at locus L.")
  ef(pedlr(ok, transform(geno, locus = c("L", "Q")), fr),
     "pedlr: `geno` has the locus Q, which `freq` does not list.")
  # nobody typed at any locus, with both pedigrees given
  ef(pedlr(ok, transform(geno, a1 = NA, a2 = NA), fr,
           alt = data.frame(id = c("f", "c"), fid = NA, mid = NA,
                            stringsAsFactors = FALSE)),
     "pedlr: `geno` must type someone.")
})

test_that("a locus of one allele cannot mutate", {
  ok <- data.frame(id = c("f", "m", "c"), fid = c(NA, NA, "f"),
                   mid = c(NA, NA, "m"), stringsAsFactors = FALSE)
  # every allele is that one: the mutation matrix is the identity, and
  # both pedigrees have likelihood 1
  r <- pedlr(ok, data.frame(id = c("f", "c"), locus = "S", a1 = 5, a2 = 5,
                            stringsAsFactors = FALSE),
             data.frame(locus = "S", allele = 5, freq = 1,
                        stringsAsFactors = FALSE), mut = "equal")
  expect_identical(unlist(r$locus[1, c("l1", "l2", "lr")]),
                   c(l1 = 0, l2 = 0, lr = 1))
})

test_that("a pedigree whose tables exceed the bound is refused", {
  # a loop (a child of half siblings) untyped at 100 alleles: summing out
  # an allele needs a table of four alleles, 1e8 cells, past 2^26
  lp <- data.frame(id = letters[1:8],
                   fid = c(NA, NA, NA, "a", "a", NA, "d", "d"),
                   mid = c(NA, NA, NA, "b", "c", NA, "e", "f"),
                   stringsAsFactors = FALSE)
  big <- data.frame(locus = "B", allele = 1:100, freq = 0.01,
                    stringsAsFactors = FALSE)
  gb <- data.frame(id = c("g", "h"), locus = "B", a1 = c(1, 2), a2 = c(2, 3),
                   stringsAsFactors = FALSE)
  expect_error(
    pedlr(lp, gb, big),
    "pedlr: the pedigrees are too large for exact computation at locus B.",
    fixed = TRUE
  )
})

test_that("a table too large to build is refused before it is built", {
  # an untyped child of untyped parents at 2000 alleles: its table over
  # its allele and its parents' would hold 8e9 cells, past 2^26; the
  # bound is checked before the table (and with mut = "none" no mutation
  # matrix of 2000^2) is made, so this allocates nothing large
  p3 <- data.frame(id = c("f", "m", "c", "u"), fid = c(NA, NA, "f", NA),
                   mid = c(NA, NA, "m", NA), stringsAsFactors = FALSE)
  g <- data.frame(id = "u", locus = "W", a1 = 1, a2 = 2,
                  stringsAsFactors = FALSE)
  w <- data.frame(locus = "W", allele = 1:2000, freq = 1 / 2000,
                  stringsAsFactors = FALSE)
  msg <- "pedlr: the pedigrees are too large for exact computation at locus W."
  expect_error(pedlr(p3, g, w), msg, fixed = TRUE)
  # a typed trio needs small tables, but a mutation matrix at 9000
  # alleles would hold 8.1e7 cells: refused before it is made
  w9 <- data.frame(locus = "W", allele = 1:9000, freq = 1 / 9000,
                   stringsAsFactors = FALSE)
  t3 <- data.frame(id = c("f", "m", "c"), fid = c(NA, NA, "f"),
                   mid = c(NA, NA, "m"), stringsAsFactors = FALSE)
  g3 <- data.frame(id = c("f", "m", "c"), locus = "W", a1 = 1, a2 = 2,
                   stringsAsFactors = FALSE)
  expect_error(pedlr(t3, g3, w9, mut = "equal"), msg, fixed = TRUE)
})

test_that("the pedigree binding refuses columns, alt and mut it cannot use", {
  ok <- data.frame(id = c("f", "m", "c"), fid = c(NA, NA, "f"),
                   mid = c(NA, NA, "m"), stringsAsFactors = FALSE)
  geno <- data.frame(id = c("f", "c"), locus = "L", a1 = c(1, 1),
                     a2 = c(2, 3), stringsAsFactors = FALSE)
  fr <- data.frame(locus = "L", allele = 1:3, freq = c(0.2, 0.3, 0.5),
                   stringsAsFactors = FALSE)
  ef <- function(call, msg) expect_error(call, msg, fixed = TRUE)
  ef(pedlr(ok, transform(geno, locus = as.Date("2024-01-01")), fr),
     "pedlr: `geno` must hold labels: text or numbers.")
  ef(pedlr(ok, geno, fr, alt = 1),
     "pedlr: `alt` must be NULL or a data frame with columns id, fid and mid.")
  ef(pedlr(ok, geno, fr, mut = NA_character_),
     "pedlr: `mut` must be one of none, equal, step.")
})

test_that("pedlr() adds the rest of the frequencies as one more allele", {
  ped <- data.frame(id = c("AF", "M", "C"), fid = c(NA, NA, "AF"),
                    mid = c(NA, NA, "M"))
  alt <- data.frame(id = c("AF", "M", "C", "X"), fid = c(NA, NA, "X", NA),
                    mid = c(NA, NA, "M", NA))
  ge <- data.frame(id = c("AF", "M", "C"), locus = "D3", a1 = c(14, 15, 15),
                   a2 = c(16, 15, 14))
  fq <- function(a, f) data.frame(locus = "D3", allele = a, freq = f)
  e <- function(f) pedlr(ped, ge, f, alt, mut = "equal", rate = 0.01)$locus
  # 1 - 3e-8: a rest allele of 3e-8, as if it were listed
  expect_equal(e(fq(14:16, c(0.4, 0.3, 0.3 - 3e-8))),
               e(fq(c(14:16, 99), c(0.4, 0.3, 0.3 - 3e-8, 3e-8))),
               tolerance = 1e-12)
  # within 1e-9 of 1: divided by the sum
  expect_equal(e(fq(14:16, c(0.4, 0.3, 0.3 - 5e-10))),
               e(fq(14:16, c(0.4, 0.3, 0.3 - 5e-10) / (1 - 5e-10))),
               tolerance = 1e-12)
  st <- function(f) pedlr(ped, ge, f, alt, mut = "step", rate = 0.01)$locus
  expect_equal(st(fq(14:16, c(0.4, 0.3, 0.3 - 5e-7))),
               st(fq(14:16, c(0.4, 0.3, 0.3 - 5e-7) / (1 - 5e-7))),
               tolerance = 1e-12)
  expect_error(st(fq(14:16, c(0.4, 0.3, 0.29))), "sum to 1")
})
