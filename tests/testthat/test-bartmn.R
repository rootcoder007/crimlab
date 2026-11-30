# bartfx(keep = TRUE) with predict(), and fam = "multinom".

set.seed(7)
bx <- cbind(a = runif(60), b = runif(60))
bn <- cbind(a = c(0.1, 0.9), b = c(0.5, 0.2))
by <- 1 + (bx[, 1] > 0.5) + rnorm(60, sd = 0.2)
bc <- factor(ifelse(bx[, 1] + rnorm(60, sd = 0.2) > 0.5, "yes", "no"))
b3 <- factor(cut(bx[, 1] + rnorm(60, sd = 0.1), c(-Inf, 0.33, 0.66, Inf),
                 labels = c("low", "mid", "high")))

