# Reference values of tests/testthat/test-itsreg.R: the Newey-West
# covariances of sandwich::NeweyWest() (prewhite = FALSE, adjust = TRUE)
# and the bandwidth of sandwich::bwNeweyWest() for the fits the tests
# build. From the package root:
#   Rscript dev/ref/itsreg.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "sandwich"
source(file.path("dev", "ref", "put.R"))

nw <- function(f, ...) {
  unname(sandwich::NeweyWest(f, ..., prewhite = FALSE, adjust = TRUE))
}
its <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
         48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)
t <- 1:24
p <- as.numeric(t > 12)
f <- lm(its ~ t + p + I((t - 12) * p))
ls <- list(
  lag = stats::setNames(lapply(0:4, function(l) nw(f, lag = l)),
                        paste0("l", 0:4)),
  auto = nw(f)
)
set.seed(3)
z <- cumsum(rnorm(150)) + 0.1 * (1:150) - 3 * (1:150 > 90)
tt <- 1:150
pp <- as.numeric(tt > 90)
fz <- lm(z ~ tt + pp + I((tt - 90) * pp))
ls$z <- list(inp = sum(z), nw = nw(fz),
             bw = floor(sandwich::bwNeweyWest(fz, prewhite = FALSE)))
ex <- c(rep(1000, 12), rep(1100, 12))
fp <- glm(its ~ t + p + I((t - 12) * p), poisson, offset = log(ex),
          control = glm.control(epsilon = 1e-14))
ls$pois <- nw(fp, lag = 1)
set.seed(5)
n <- 60
t <- 1:n
y <- 20 + 0.2 * t - 4 * (t > 24) + 0.3 * (t - 24) * (t > 24) -
  2 * (t > 40) + 3 * sin(2 * pi * t / 12) + rnorm(n)
fh <- lm(y ~ t + I(t > 24) + I((t - 24) * (t > 24)) + I(t > 40) +
           I((t - 40) * (t > 40)) + sin(2 * pi * t / 12) +
           cos(2 * pi * t / 12) + sin(4 * pi * t / 12) +
           cos(4 * pi * t / 12))
ls$harm <- list(inp = sum(y), nw = nw(fh, lag = 1))
put(ls, "itsreg", need)
