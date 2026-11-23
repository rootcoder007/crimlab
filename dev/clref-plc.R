# Reference cases of vodprp(), itsreg(), sndcmp(), locqt() and snapln()
# for the command line, the JSON entry and the Python package, in the
# format of dev/clref.R: source this file after the helpers of dev/clref.R
# (js(), ok(), bad()) are defined, before the cases are written. Dates are
# given as text (a Date reaches JSON as its day count, which the bridge
# also reads); `tz` as offsets (an Olson name is for R only).

# vodprp()
vd <- rep(c("2018-06-21", "2018-12-21", "2018-03-20", "2018-09-15"), 6)
set.seed(42)
vt <- round(runif(24, 16.5, 21.5), 4)
vg <- rep(c("a", "b", "c"), 8)
vz <- rep(c(-5, -6, -5, -5), 6)
ok("vodprp", date = c("2018-06-21", "2018-12-21"), time = c(12, 12),
   grp = c("a", "a"), lat = 36.1627, lon = -86.7816, tz = c(-5, -6))
ok("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627, lon = -86.7816,
   tz = vz, k = 3)
ok("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627, lon = -86.7816,
   tz = vz, k = 3, ref = "b", drop = FALSE, level = 0.9)
ok("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627, lon = -86.7816,
   tz = vz, k = 3, win = "morning")
ok("vodprp", date = c("2018-06-21", "2018-12-21", NA), time = c("19:00",
   "19:00", "20:00"), grp = c("a", "b", "a"), lat = c(36, 37, 36),
   lon = -86.8, tz = c(-5, -6, -5))
ok("vodprp", date = "2018-06-21", time = 12, grp = "a", lat = 69.65,
   lon = 18.96, tz = 2)
bad("vodprp", date = "June", time = 1, grp = "a", lat = 0, lon = 0)
bad("vodprp", date = "2018-06-21", time = "25:00", grp = "a", lat = 0,
    lon = 0)
bad("vodprp", date = "2018-06-21", time = "7 pm", grp = "a", lat = 0,
    lon = 0)
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 91, lon = 0)
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 0, lon = 0,
    zen = 90)
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 0, lon = 0,
    k = 8)
bad("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627,
    lon = -86.7816, tz = vz, ref = "q")
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 0, lon = 0,
    level = 1)

# itsreg()
iy <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
        48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)
ok("itsreg", y = iy, at = 12, lag = 2)
ok("itsreg", y = iy, at = 12)
ok("itsreg", y = iy, at = 12, mthd = "pw")
ok("itsreg", y = iy, at = 12, mthd = "poisson", expo = rep(c(1000, 1100),
   each = 12), lag = 1, k = c(0, 3))
ok("itsreg", y = iy, at = 12, mthd = "quasi", level = 0.9)
ok("itsreg", y = iy, t = 2001:2024, at = c(2008, 2016), lag = 1,
   seas = rep(c("a", "b", "c", "d"), 6))
ok("itsreg", y = iy, at = 12, harm = 1, per = 6, lag = 0)
ok("itsreg", y = iy, at = 12, lag = 2,
   ctl = round(40 + 0.5 * (1:24) + 3 * sin(1:24), 2))
ok("itsreg", y = c(2:7, seq(20, 30, 2)), at = 6, lag = 1)
bad("itsreg", y = iy)
bad("itsreg", y = iy, at = 30)
bad("itsreg", y = iy, at = 2)
bad("itsreg", y = iy, at = 12, mthd = "pw", ctl = iy)
bad("itsreg", y = iy, at = 12, expo = rep(1, 24))
bad("itsreg", y = iy, at = 12, lag = 24)
bad("itsreg", y = iy, at = 12, harm = 1)
bad("itsreg", y = iy, at = 12, harm = 1, per = 1)

# sndcmp()
sx <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
sy <- as.vector(nottem)[1:60]
ok("sndcmp", y = sx, per = 4)
ok("sndcmp", y = sx, per = 4, type = "mult", start = 3)
ok("sndcmp", y = replace(sy, c(20, 33), NA), per = 12)
ok("sndcmp", y = sy, per = 12, mthd = "stl")
ok("sndcmp", y = sy, per = 12, mthd = "stl", ns = 7, robust = TRUE)
ok("sndcmp", y = sy, per = 12, mthd = "stl", ns = 9, sdeg = 1, tdeg = 0,
   nt = 21, sjump = 1, tjump = 3, ljump = 2)
ok("sndcmp", y = c(sx, 18), per = 4, mthd = "stl", type = "mult", ns = 7,
   ni = 3, no = 4)
bad("sndcmp", y = sx)
bad("sndcmp", y = sx, per = 1)
bad("sndcmp", y = sx[1:8], per = 4, mthd = "stl")
bad("sndcmp", y = c(0, sx), per = 4, type = "mult")
bad("sndcmp", y = c(NA, sx), per = 4, mthd = "stl")
bad("sndcmp", y = sx, per = 4, mthd = "stl", ns = "weekly")
bad("sndcmp", y = sx, per = 4, mthd = "stl", ns = 7, sdeg = 2)
bad("sndcmp", y = sx, per = 4, start = 5)

# locqt()
lm3 <- matrix(c(30, 10, 5, 20, 40, 15, 10, 10, 60), 3, byrow = TRUE)
ok("locqt", area = lm3)
ok("locqt", area = replace(lm3, 3, 0), ci = "exact", level = 0.9)
ok("locqt", area = lm3, ref = c(500, 300, 200))
ok("locqt", area = lm3, ref = c(0.5, 0.3, 0.2))
ok("locqt", area = lm3, pop = c(1000, 3000, 2500), ci = "exact")
ok("locqt", area = c("A", "A", "B", "B", "B", NA), type = c("x", "y",
   "x", "x", "y", "y"), w = c(3, 1, 2, 5, 4, 9))
ok("locqt", area = c("A", "B", "A"), type = c("x", "x", "y"),
   pop = c(B = 10, A = 30))
bad("locqt", area = 1:3)
bad("locqt", area = c("a", "b"), type = "x")
bad("locqt", area = lm3, w = 1)
bad("locqt", area = -lm3)
bad("locqt", area = lm3 * 0)
bad("locqt", area = lm3, ref = 1:3, pop = 1:3)
bad("locqt", area = lm3, ref = 1:2)
bad("locqt", area = c("A", "B"), type = c("x", "y"), pop = c(A = 1, C = 2))

# snapln()
sseg <- data.frame(id = c("s1", "s1", "s2", "s2"), x = c(0, 10, 10, 10),
                   y = c(0, 0, 0, 8))
ok("snapln", x = c(3, 9, 12, 5), y = c(2, 1, 4, -1), seg = sseg)
ok("snapln", x = c(3, 30, NA), y = c(2, 2, 1),
   seg = list(s1 = cbind(c(0, 10), c(0, 0)), s2 = cbind(c(10, 10), c(0, 8))),
   maxd = 5)
ok("snapln", x = cbind(c(5, 1, 4), c(3, 1, 7)),
   seg = list(cbind(c(0, 4, 4), c(0, 0, 6)), cbind(c(0, 0), c(0, 10))))
ok("snapln", x = data.frame(lon = -79.39, lat = 43.651),
   seg = data.frame(id = c(1, 1), lon = c(-79.40, -79.38),
                    lat = c(43.65, 43.65)), lonlat = TRUE)
set.seed(7)
ok("snapln", x = round(runif(30, 0, 100), 2), y = round(runif(30, 0, 100), 2),
   seg = data.frame(id = rep(1:12, each = 3),
                    x = round(runif(36, 0, 100), 2),
                    y = round(runif(36, 0, 100), 2)))
bad("snapln", x = 1:3, seg = sseg)
bad("snapln", x = 1:3, y = 1:2, seg = sseg)
bad("snapln", x = 1, y = 1)
bad("snapln", x = 1, y = 1, seg = list(a = cbind(1, 1)))
bad("snapln", x = 1, y = 1, seg = sseg, maxd = -1)
bad("snapln", x = data.frame(lon = 1, lat = 1), seg = sseg)
