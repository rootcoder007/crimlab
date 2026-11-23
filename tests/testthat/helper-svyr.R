# The data of the tests of svyrep(), svyglr(), svystd() and panatt():
# the stratified cluster sample of helper-svy.R with an age band, a sex,
# an exposure and outcomes for the three regressions; 30 rescaled
# bootstrap replicates of its weights (Rao and Wu 1988: n_h - 1 blocks
# drawn with replacement in each region); and a three-wave panel.
svrdata <- function() {
  d <- svdata()
  set.seed(4)
  d$age <- sample(c("a1", "a2", "a3"), 180, TRUE)
  d$sex <- sample(c("f", "m"), 180, TRUE)
  d$e <- runif(180, 1, 3)
  d$a <- rnorm(180)
  d$yg <- 1 + 2 * d$a + (d$sex == "m") + rnorm(180)
  d$yb <- rbinom(180, 1, plogis(-0.3 + 0.6 * d$a + 0.5 * (d$age == "a2")))
  d$yc <- rpois(180, d$e * exp(0.2 + 0.3 * d$a - 0.4 * (d$sex == "m")))
  d
}

svrboot <- function(d, R = 30) {
  set.seed(11)
  vapply(seq_len(R), function(r) {
    f <- numeric(nrow(d))
    for (h in unique(d$region)) {
      b <- unique(d$block[d$region == h])
      k <- tabulate(match(sample(b, length(b) - 1, TRUE), b), length(b))
      i <- d$region == h
      f[i] <- k[match(d$block[i], b)] * length(b) / (length(b) - 1)
    }
    d$w * f
  }, d$w)
}

svrpanel <- function() {
  set.seed(7)
  n <- 200
  b <- data.frame(id = 1:n, age = round(runif(n, 16, 60)),
                  sex = sample(c("f", "m"), n, TRUE), bw = runif(n, 1, 3),
                  stringsAsFactors = FALSE)
  p <- do.call(rbind, lapply(1:3, function(t) cbind(b, wave = t)))
  p$y <- rbinom(3 * n, 1, 0.4)
  g2 <- rbinom(n, 1, plogis(-1.2 - 0.04 * (b$age - 38) +
                              0.5 * (b$sex == "m")))
  g3 <- pmax(g2, rbinom(n, 1, 0.2))
  p$y[p$wave == 2 & g2 == 1] <- NA
  p$y[p$wave == 3 & g3 == 1] <- NA
  p[!(p$wave == 3 & p$id %in% 1:10), ]
}
