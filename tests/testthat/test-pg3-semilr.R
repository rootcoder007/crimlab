# semilr() on one marker, one unknown under hd, summed by hand.

test_that("semilr() is the drop-out/drop-in sum of its help", {
  alle <- data.frame(locus = "L", allele = c("a", "b"))
  freq <- data.frame(locus = "L", allele = c("a", "b", "c"),
                     freq = c(0.2, 0.3, 0.5))
  ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "b")
  D <- 0.1
  C <- 0.05
  r <- semilr(alle, freq, ref, hp = "S", nc = 1, d = D, pc = C)
  p <- c(a = 0.2, b = 0.3, Q = 0.5)
  pe <- function(g) {
    m <- table(factor(g, names(p)))
    E <- c("a", "b")
    seen <- prod(ifelse(m[E] > 0, 1 - D^m[E], 1))
    q <- if (m["Q"] > 0) D^m["Q"] else 1
    din <- if (all(m[E] > 0)) 1 - C else prod(C * p[E][m[E] == 0])
    unname(din * seen * q)
  }
  lhp <- pe(c("a", "b"))
  al <- names(p)
  lhd <- 0
  for (i in 1:3) for (j in i:3) {
    pg <- if (i == j) p[i]^2 else 2 * p[i] * p[j]
    lhd <- lhd + pg * pe(al[c(i, j)])
  }
  expect_equal(r$lr, unname(lhp / lhd), tolerance = 1e-12)
})
