# The formulas of the oaxbd() help page, computed from their definitions.

test_that("oaxbd() parts and standard errors are those of its help", {
  set.seed(11)
  n <- 60
  g <- rep(c("a", "b"), each = n / 2)
  x <- cbind(u = rnorm(n), v = rpois(n, 2))
  y <- 1 + x[, 1] + 0.5 * x[, 2] + (g == "a") + rnorm(n)
  r <- oaxbd(y, x, g, ref = "b")
  fit <- function(s) {
    X <- cbind(1, x[s, ])
    m <- lm.fit(X, y[s])
    s2 <- sum(m$residuals^2) / (sum(s) - 3)
    S <- cov(X)
    S[1, ] <- S[, 1] <- 0
    list(b = m$coefficients, V = s2 * solve(crossprod(X)),
         xm = colMeans(X), Vx = S / sum(s))
  }
  A <- fit(g == "a")
  B <- fit(g == "b")
  D <- A$xm - B$xm
  dl <- A$b - B$b
  VD <- A$Vx + B$Vx
  Vd <- A$V + B$V
  v2 <- function(u, Vu, w, Vw) sqrt(c(w %*% Vu %*% w + u %*% Vw %*% u))
  est <- c(mean(y[g == "a"]) - mean(y[g == "b"]), sum(D * B$b),
           sum(A$xm * dl), sum(D * A$b), sum(B$xm * dl), sum(D * B$b),
           sum(B$xm * dl), sum(D * dl))
  se <- c(sqrt(var(y[g == "a"]) / 30 + var(y[g == "b"]) / 30),
          v2(D, VD, B$b, B$V), v2(A$xm, A$Vx, dl, Vd),
          v2(D, VD, A$b, A$V), v2(B$xm, B$Vx, dl, Vd),
          v2(D, VD, B$b, B$V), v2(B$xm, B$Vx, dl, Vd), v2(D, VD, dl, Vd))
  dc <- r$dec[match(c("gap", "exp", "unexp", "expa", "unexpa", "endow",
                      "coef", "inter"), r$dec$part), ]
  expect_equal(dc$est, est, tolerance = 1e-10)
  expect_equal(dc$se, se, tolerance = 1e-10)
  expect_equal(dc$lo, est - qnorm(0.975) * se, tolerance = 1e-10)
  expect_equal(r$by$expse, sqrt(D^2 * diag(B$V) + B$b^2 * diag(VD)),
               tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(r$by$unexpse, sqrt(A$xm^2 * diag(Vd) + dl^2 * diag(A$Vx)),
               tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(r$coef$bse, sqrt(diag(B$V)), tolerance = 1e-10,
               ignore_attr = TRUE)
})
