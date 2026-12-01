# The seven spatial results keep their printout: print() shows the bare
# value as before the class (the reference below was recorded from it).

local({
  set.seed(3)
  x <- runif(40)
  y <- runif(40)
  w <- c(0, 1, 0, 1)
  test_that("cgstat: class, the printout of before, plot", {
    r <- cgstat(x, y)
    expect_s3_class(r, "cgstat")
    ref <- c(paste0("         w         mx         my      ",
             "   sx         sy        sdd         gx "),
      paste0("40.0000000  0.4622470  0.4968189  0.26",
             "00769  0.3072332  0.4025323  0.3658519 "),
      "        gy         hx         hy ", " 0.3767478  0.2125170  0.2516059 "
      )
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r, cbind(x, y)))
    expect_no_error(plot(r))
  })
  test_that("sdell: class, the printout of before, plot", {
    r <- sdell(x, y)
    expect_s3_class(r, "sdell")
    ref <- c("       mx        my         a         b     angle      area ",
      "0.4622470 0.4968189 0.3095436 0.2573228 1.3495937 0.2502360 "
      )
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r, cbind(x, y)))
    expect_no_error(plot(r))
  })
  test_that("nnidx: class, the printout of before, plot", {
    r <- nnidx(cbind(x, y), win = w, kmax = 2)
    expect_s3_class(r, "nnidx")
    ref <- c("$order",
      "  k       mean        exp     ratio pclu preg         sd",
      "1 1 0.07525678 0.07905694 0.9519313  NaN  NaN 0.04132490",
      "2 2 0.11148877 0.11858541 0.9401559  NaN  NaN 0.04304642",
      "", "$ce", "   donnelly       ratio           z          zc ",
      " 0.08484837  0.88695610 -0.58159452 -1.25336877 ", "", "$dist",
      "NULL", "")
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r))
  })
  test_that("ripenv: class, the printout of before, plot", {
    r <- ripenv(x, y, w, c(0.05, 0.1, 0.2), nsim = 19, seed = 1)
    expect_s3_class(r, "ripenv")
    ref <- c("$env", "     r          obs          lo         hi          mean",
      "1 0.05  0.003447424 -0.02143115 0.02301175 -0.0001696945",
      "2 0.10 -0.007539460 -0.02183399 0.02861930 -0.0008749239",
      "3 0.20 -0.005845394 -0.02290216 0.02356482 -0.0002442489", "",
      "$test", "         t          p ", "0.00753946 0.95000000 ",
      "")
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r))
  })
  test_that("kmpart: class, the printout of before, plot", {
    r <- kmpart(x, y, k = 3, seed = 1)
    expect_s3_class(r, "kmpart")
    ref <- c("$cl",
      paste0(" [1] 1 3 1 2 1 1 1 1 1 3 1 1 3 3 3 3 2 1",
             " 1 1 2 1 2 1 2 1 3 3 1 1 2 2 2 3 2 2 1 1"),
      "[39] 3 2", "", "$cen", "          x         y  n        ss       sd",
      "1 0.4716731 0.2068959 19 1.5601164 4.874137",
      "2 0.2507552 0.6970223 11 0.2934707 1.690710",
      "3 0.6769781 0.8274487 10 0.3797630 1.747078",
      "",
      "$fit",
      "      ss       sd     iter     conv ",
      "2.233350 8.311926 4.000000 1.000000 ", "")
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r, cbind(x, y)))
    expect_no_error(plot(r))
  })
  test_that("nnhclu: class, the printout of before, plot", {
    r <- nnhclu(x, y, fixd = 0.15, minpts = 3)
    expect_s3_class(r, "nnhclu")
    ref <- c("$cl",
      "      [,1] [,2] [,3]",
      " [1,]    4   NA   NA",
      " [2,]    5   NA   NA",
      " [3,]   NA   NA   NA", " [4,]    6   NA   NA", " [5,]   NA   NA   NA",
      " [6,]    1   NA   NA", " [7,]    4   NA   NA", " [8,]    4   NA   NA",
      " [9,]    1   NA   NA", "[10,]    2   NA   NA", "[11,]    1   NA   NA",
      "[12,]    1   NA   NA", "[13,]    2   NA   NA", "[14,]    2   NA   NA",
      "[15,]    5   NA   NA", "[16,]    5   NA   NA", "[17,]   NA   NA   NA",
      "[18,]    1   NA   NA", "[19,]    7   NA   NA", "[20,]    4   NA   NA",
      "[21,]    3   NA   NA", "[22,]   NA   NA   NA", "[23,]    3   NA   NA",
      "[24,]    4   NA   NA", "[25,]    3   NA   NA", "[26,]   NA   NA   NA",
      "[27,]    2   NA   NA", "[28,]   NA   NA   NA", "[29,]    1   NA   NA",
      "[30,]    7   NA   NA", "[31,]    3   NA   NA", "[32,]    3   NA   NA",
      "[33,]   NA   NA   NA", "[34,]    2   NA   NA", "[35,]    6   NA   NA",
      "[36,]    6   NA   NA", "[37,]    7   NA   NA", "[38,]    4   NA   NA",
      "[39,]    2   NA   NA", "[40,]    3   NA   NA", "", "$clusters",
      "  order points units        mx        my        wx        wy          a",
      "1     1      6     6 0.5771928 0.2684609 0.5797352 0.2770276 0.07282573",
      "2     1      6     6 0.5590815 0.8654778 0.5671365 0.8431825 0.10773010",
      "3     1      6     6 0.2590256 0.7762050 0.2368850 0.7666060 0.09952378",
      "4     1      6     6 0.1937228 0.1635733 0.2019463 0.1645970 0.10685925",
      "5     1      3     3 0.8350482 0.8469883 0.8550786 0.8461573 0.06313256",
      "6     1      3     3 0.3074714 0.5451616 0.3276187 0.5545558 0.04979439",
      "7     1      3     3 0.8475920 0.1280305 0.8849419 0.1385033 0.08534821",
      "           b     angle thresh", "1 0.05899947 3.0759783   0.15",
      "2 0.03834455 2.0718532   0.15", "3 0.02230486 2.9921688   0.15",
      "4 0.06920139 1.0160029   0.15", "5 0.02840896 1.3700004   0.15",
      "6 0.01129121 0.5565339   0.15", "7 0.01816135 0.3756873   0.15",
      "")
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r, cbind(x, y)))
    expect_no_error(plot(r))
  })
  test_that("stacel: class, the printout of before, plot", {
    r <- stacel(x, y, win = w, r = 0.2, top = 5, minpts = 3)
    expect_s3_class(r, "stacel")
    ref <- c("$cl",
      paste0(" [1] NA NA NA  2  1  1 NA NA  1 NA  1  ",
             "1 NA NA NA NA NA  1 NA NA  2 NA  2 NA  2"),
      "[26]  1 NA NA  1  1  2  2 NA NA  2  2 NA NA NA  2", "", "$clusters",
      paste0("  points        mx        my        wx ",
             "       wy         a          b    angle"),
      paste0("1      9 0.6235677 0.2697129 0.6043941 ",
             "0.2676222 0.1122915 0.08437419 2.505787"),
      paste0("2      9 0.2751742 0.6991905 0.2562482 ",
             "0.7381780 0.1240132 0.07553837 1.960592"),
      "")
    expect_identical(capture.output(print(r)), ref)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(r, cbind(x, y)))
    expect_no_error(plot(r))
  })
})
