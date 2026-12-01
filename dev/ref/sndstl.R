# Reference values of tests/testthat/test-sndcmp.R ("STL equals stl() step
# for step"): R's stl() of the same series and options, summarised per
# component (sum, sum of squares and five values) with the parameters
# stl() reports. stl() of R 4.1 gives other trends for these series, so
# the test reads these values instead of calling the running R's stl().
# From the package root:
#   Rscript dev/ref/sndstl.R
need <- "stats"
source(file.path("dev", "ref", "put.R"))

sx <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
dg <- function(v) {
  v <- as.vector(v)
  n <- length(v)
  c(sum(v), sum(v^2), v[c(1L, 2L, n %/% 2L, n - 1L, n)])
}
b <- list(
  list(nottem, list(s.window = "periodic")),
  list(nottem, list(s.window = 7)),
  list(log(AirPassengers), list(s.window = 13, robust = TRUE)),
  list(co2, list(s.window = 21, s.degree = 1, t.degree = 0)),
  list(co2, list(s.window = 9, t.window = 41, l.window = 15, s.jump = 1,
                 t.jump = 3, l.jump = 7)),
  list(UKDriverDeaths, list(s.window = 11, inner = 3, outer = 4)),
  list(ts(sx, frequency = 4), list(s.window = 7)),
  list(ts(c(sx, 18), frequency = 4), list(s.window = 7, robust = TRUE)),
  list(ldeaths, list(s.window = 8, t.window = 10))
)
cs <- lapply(b, function(a) {
  s <- do.call(stats::stl, c(list(a[[1L]]), a[[2L]]))
  list(trend = dg(s$time.series[, "trend"]),
       seasonal = dg(s$time.series[, "seasonal"]),
       remainder = dg(s$time.series[, "remainder"]),
       rw = dg(s$weights),
       par = unname(c(s$win, s$deg, s$jump, s$inner, s$outer)))
})
s <- stats::stl(log(AirPassengers), 13)
put(list(cases = cs,
         mult = list(trend = dg(exp(s$time.series[, "trend"])),
                     remainder = dg(exp(s$time.series[, 3L])))),
    "sndstl", need)
