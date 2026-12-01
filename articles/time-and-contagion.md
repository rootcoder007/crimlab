# Events in time: contagion, trends and operations

Self-exciting processes, trends, change points, survival, forecasts and
the other methods for events in time.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Time, contagion and operations

### Hawkes process: self-exciting event times

[`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md):
Fits a self-exciting (Hawkes) point process to event times, such as the
times of shootings, burglaries or calls for service, by maximum
likelihood: a background rate and, on top of it, a rise in the rate
after each event that dies away with the time since. The fitted
branching ratio `eta` is the expected number of events each event
triggers; it says how much of the record is contagion rather than
background.

``` r

x <- hwksim(c(a0 = log(0.5), eta = 0.5, beta = 2), 200, seed = 1)
fit <- hwkfit(x$t, 200)
fit
#> hwkfit: 219 events in [0, 200]; exp kernel, const baseline
#>             est         se
#> a0   -0.3948088 0.13638108
#> eta   0.3874376 0.07837729
#> beta  2.4507950 0.80140193
#> branching ratio 0.3874376, mean cluster size 1.632487; log-likelihood -177.8257, AIC 361.6514
hwkfit(x$t, 200, kernel = c("exp", "lomax"))$cmp
#>   kernel  base    loglik k      aic      bic       eta conv
#> 1    exp const -177.8257 3 361.6514 371.8186 0.3874376 TRUE
#> 2  lomax const -177.8102 4 363.6204 377.1767 0.3948362 TRUE
```

### Hawkes process: time-rescaling residuals

[`hwkres()`](https://rootcoder007.github.io/crimlab/reference/hwkres.md):
Transforms event times by the compensator of a Hawkes process, Lambda(t)
= integral_0^t lambda: under the model the gaps tau_i = Lambda(t_i) -
Lambda(t\_(i-1)) (with t_0 = 0) are independent standard exponentials,
so `u = 1 - exp(-tau)` are uniform on \[0, 1\]. The Kolmogorov-Smirnov
test compares `u` with the uniform, with R’s exact p-value below 100
events without ties and the limiting distribution otherwise, as
[`stats::ks.test()`](https://rdrr.io/r/stats/ks.test.html) does.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
uniform quantile plot with the test’s 95% band.

``` r

x <- hwksim(c(a0 = log(0.5), eta = 0.5, beta = 2), 200, seed = 1)
r <- hwkres(hwkfit(x$t, 200))
r
#> hwkres: 219 rescaled gaps, mean 0.9965042 (1 under the model)
#> Kolmogorov-Smirnov D 0.04543387, p 0.7566163
plot(r)
```

![](time-and-contagion_files/figure-html/hwkres-1.png)

``` r

plot(r)
```

![](time-and-contagion_files/figure-html/hwkres-plot-1.png)

### Hawkes process: simulation

[`hwksim()`](https://rootcoder007.github.io/crimlab/reference/hwksim.md):
Simulates a Hawkes process on \[0, hor\] by its branching construction
(Hawkes and Oakes 1974): background events from the baseline (by
thinning for the `"cycle"` baseline), and from each event a Poisson
number, mean `eta`, of offspring at lags drawn from the kernel, and so
on over the generations. With `win` the process is in space and time:
background events fall uniformly in the rectangle, the baseline is then
per unit area, and each offspring lands at a normal offset (standard
deviation `sigma`) from its parent; offspring outside the window or past
`hor` are not recorded and have no offspring of their own.

``` r

hwksim(c(a0 = log(0.2), eta = 0.6, beta = 1), 50, seed = 2)
#>           t gen
#> 1  3.779322   0
#> 2  5.409217   0
#> 3  5.830663   1
#> 4 19.823215   0
#> 5 41.169353   0
#> 6 43.814177   0
#> 7 47.958169   0
hwksim(c(a0 = log(0.01), eta = 0.5, beta = 1), 50,
       win = c(0, 10, 0, 10), sigma = 0.5, seed = 2)
#>             t         x          y gen
#> 1   0.7558644 2.7817962 9.44022175   0
#> 2   5.0250919 4.1078544 5.63426436   0
#> 3   5.6439173 7.9226136 8.71437679   0
#> 4   5.8455903 4.3860809 2.51810339   0
#> 5   6.2600360 2.5425145 3.53493812   0
#> 6   6.2795482 3.8141362 3.00022453   1
#> 7   6.6432253 5.2072984 6.15998044   0
#> 8   6.7455495 3.2657857 2.31626277   2
#> 9   6.8278771 2.4776334 3.29482576   1
#> 10  6.9425536 5.5879856 6.95949979   1
#> 11  6.9822829 6.0630669 6.86957430   2
#> 12  7.1181333 5.2380366 6.99909144   2
#> 13  7.3132013 2.1007573 3.96759684   2
#> 14  7.5838953 6.0267515 6.38383203   3
#> 15  7.6171488 0.2010294 7.68373046   0
#> 16  7.8070600 2.3098969 3.22328722   2
#> 17  7.9725648 4.3991280 8.65889161   0
#> 18  8.4336242 2.4998831 1.23978171   0
#> 19  8.7651830 3.0451196 1.92151322   0
#> 20  9.5973703 3.0282385 2.08734045   1
#> 21  9.9788630 2.7943792 1.72271002   2
#> 22 10.2815589 2.3280140 2.00603858   1
#> 23 10.5906681 9.8982000 6.65449348   0
#> 24 13.2249343 4.8022337 6.35120197   0
#> 25 13.7762147 9.3813953 9.86344192   0
#> 26 16.4964749 7.4380201 3.08627689   0
#> 27 19.4665738 3.6378755 1.11373616   0
#> 28 21.4640228 0.1711280 9.44328030   0
#> 29 21.7501895 1.7312635 2.79493744   0
#> 30 23.3361286 5.8550391 2.04369776   0
#> 31 23.3930484 3.6732670 2.49637951   0
#> 32 23.3997964 3.0788325 2.26006603   1
#> 33 24.8991851 6.2916273 4.93009234   0
#> 34 25.7717035 6.0225505 0.87353454   0
#> 35 26.2174343 5.3501118 0.04506395   1
#> 36 27.1796741 2.8546811 7.53480398   0
#> 37 27.2687672 3.1381133 7.94929237   1
#> 38 27.5287415 5.4643075 2.53895429   0
#> 39 27.8868844 3.5697834 7.94786103   2
#> 40 28.0487951 0.7400589 9.82128435   0
#> 41 28.1332378 0.8370355 9.73453659   1
#> 42 28.1346901 3.2400848 7.69178375   2
#> 43 28.4063694 3.3726705 6.98303480   2
#> 44 28.4593287 2.4103222 7.10749793   1
#> 45 28.5613906 4.8372020 5.57398610   0
#> 46 29.2513541 5.3811953 4.92634279   0
#> 47 29.3118715 2.1577357 6.90245744   2
#> 48 29.7729072 8.9359034 6.66480829   0
#> 49 29.8214111 0.4276242 0.46665971   0
#> 50 30.0611117 7.8460784 3.66011738   0
#> 51 30.2281297 9.2622706 6.80716938   1
#> 52 30.8340483 0.5566726 0.24743524   1
#> 53 30.8766715 0.8165569 0.40163501   2
#> 54 31.2352188 5.7934013 8.17072591   0
#> 55 31.2354094 9.7051802 6.81376968   0
#> 56 31.3940936 1.2732222 0.60715997   3
#> 57 31.4649534 5.6895603 8.03720520   1
#> 58 31.5320979 1.7367810 3.56895007   0
#> 59 31.8004552 3.7444842 3.14122021   0
#> 60 32.1840270 3.6770851 3.23390385   1
#> 61 32.2146054 3.4482675 2.74369493   2
#> 62 32.9851182 9.8808796 7.55774944   0
#> 63 34.7650142 7.9132115 1.54451736   0
#> 64 36.1191620 0.3849985 2.14207087   0
#> 65 37.2177942 3.9058574 8.06508471   0
#> 66 37.3812730 7.2581543 8.14312801   0
#> 67 37.9381993 8.0282612 7.85203250   1
#> 68 40.5743322 8.4680500 9.83591484   0
#> 69 41.6675908 0.7652759 0.62137742   0
#> 70 42.9158813 5.7905562 6.62290269   0
#> 71 44.0135007 2.8361013 3.24418025   0
#> 72 44.7267301 5.8962074 4.27983436   0
#> 73 45.1094756 8.9836127 8.42937211   0
#> 74 45.5569744 9.3018814 4.29741470   0
#> 75 46.1837316 3.1484411 3.34648292   0
#> 76 46.2307686 4.0845319 3.52856534   1
#> 77 46.3697213 5.7224492 8.52444086   0
#> 78 46.4604868 6.1189641 8.06749945   1
#> 79 46.7984921 5.5727714 8.62358994   1
#> 80 46.9345880 8.8856033 8.02889160   0
#> 81 47.4210017 3.5381063 4.88175888   0
#> 82 47.8285310 5.3805381 8.57126602   2
#> 83 48.2430301 4.2879965 5.08231324   0
#> 84 48.3392036 5.5440290 3.58823525   1
#> 85 48.6693339 3.5373848 5.51006011   0
#> 86 49.3792075 2.4273647 6.14111389   0
#> 87 49.3883882 6.0146442 3.40040331   2
```

### Trend in a series: rate ratio, Mann-Kendall and Theil-Sen

[`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md):
Measures the trend in a short series of counts (admissions, incidents or
placements per year) three ways.

``` r

y <- c(402, 377, 390, 368, 331, 310, 305)
trndrr(y, 2017:2023)
#> trndrr: 7 periods
#> rate ratio per period 0.9523448 (95% 0.9337437 to 0.9713165), p 1.223921e-06
#> Mann-Kendall S -19, p 0.002777778; Theil-Sen slope -17.75
# a rate: counts over a growing population
trndrr(c(20, 25, 30, 33), expo = c(1000, 1500, 2500, 2600))$rr
#>          rr        lo       hi          p          b         se      disp  over
#> 1 0.8494552 0.7109716 1.014913 0.07234571 -0.1631601 0.09079901 0.4268193 FALSE
# equal totals by quarter?
trndrr(c(5, 9, 7, 4, 6, 10, 8, 5), seas = rep(1:4, 2))$seas
#> $tab
#>   season  n expd
#> 1      1 11 13.5
#> 2      2 19 13.5
#> 3      3 15 13.5
#> 4      4  9 13.5
#> 
#> $stat
#> [1] 4.37037
#> 
#> $df
#> [1] 3
#> 
#> $p
#> [1] 0.2241485
```

``` r

res <- trndrr(y, 2017:2023)
plot(res)
```

![](time-and-contagion_files/figure-html/trndrr-plot-1.png)

### Change point: a step in a series and Pettitt’s test

[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md):
Asks whether a series moved to a new level, and where.

``` r

stpcp(c(100, 104, 98, 60, 63, 58), x = 2018:2023)
#> stpcp: 6 periods; step p-value exact over 720 orderings
#>     test k   before    after     stat         p   at
#>     step 3 100.6667 60.33333 2440.167 0.1000000 2020
#>  pettitt 3 100.6667 60.33333    9.000 0.2907114 2020
stpcp(c(100, 104, 98, 101, 97, 60, 63, 58, 61, 59), nperm = 999, seed = 1)
#> stpcp: 10 periods; step p-value from 999 orderings
#>     test k before after   stat         p
#>     step 5    100  60.2 3960.1 0.0100000
#>  pettitt 5    100  60.2   25.0 0.0661425
```

### CUSUM surveillance of counts

[`cusrv()`](https://rootcoder007.github.io/crimlab/reference/cusrv.md):
CUSUM surveillance of counts

``` r

y <- c(10, 12, 9, 11, 10, 13, 19, 22, 25, 12)
cusrv(y, start = 6)
#>    i  y expd         z        s alarm
#> 1  6 13 10.4 0.8062258 0.000000 FALSE
#> 2  7 19 10.4 2.6667468 1.626747 FALSE
#> 3  8 22 10.4 3.5970073 4.183754  TRUE
#> 4  9 25 10.4 4.5272678 7.671022  TRUE
#> 5 10 12 10.4 0.4961389 7.127161  TRUE
cusrv(y, expd = rep(11, 10), trans = "rossi", reset = TRUE)
#>     i  y expd          z        s alarm
#> 1   1 10   11 -0.3051028 0.000000 FALSE
#> 2   2 12   11  0.2982325 0.000000 FALSE
#> 3   3  9   11 -0.6181361 0.000000 FALSE
#> 4   4 11   11  0.0000000 0.000000 FALSE
#> 5   5 10   11 -0.3051028 0.000000 FALSE
#> 6   6 13   11  0.5904378 0.000000 FALSE
#> 7   7 19   11  2.2483195 1.208320 FALSE
#> 8   8 22   11  3.0321034 3.200423  TRUE
#> 9   9 25   11  3.7939546 2.753955  TRUE
#> 10 10 12   11  0.2982325 0.000000 FALSE
```

### Correlation of two series, at lags

[`xcser()`](https://rootcoder007.github.io/crimlab/reference/xcser.md):
Correlation of two series, at lags

``` r

a <- c("2019" = 120, "2020" = 98, "2021" = 105, "2022" = 130, "2023" = 141)
b <- c("2018" = 50, "2019" = 61, "2020" = 44, "2021" = 52, "2022" = 66,
       "2023" = 70)
xcser(a, b)
#> xcser: 5 periods; r 0.9840288 (95% 0.7719537 to 0.9989935), p 0.002417117
#>  lag          r
#>   -3 -0.3061542
#>   -2 -0.4281115
#>   -1  0.1949278
#>    0  0.9840288
#>    1  0.3245041
#>    2 -0.4603044
#>    3 -0.3987087
xcser(a, b, dif = TRUE)$cor
#>           r        lo        hi          p n
#> 1 0.9734683 0.1922192 0.9994666 0.02653166 4
```

``` r

res <- xcser(a, b)
plot(res)
```

![](time-and-contagion_files/figure-html/xcser-plot-1.png)

### Kaplan-Meier survival and recurrence

[`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md):
Estimates the share still without an event at each time since the start
(release, placement, a case opening, the last incident at a place) by
Kaplan-Meier, by group, with Greenwood’s standard error and the
log-scale interval of
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
(its default), each group’s median (where the curve sits at exactly 1/2,
halfway to its next fall, as `survfit()` does), and the log-rank test
between groups
([`survival::survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html)).
Each product step is a factor in \[0, 1\], so the curve starts at most 1
and never rises (`proof("kmrec")`).

``` r

kmrec(c(3, 8, 8, 12, 20, 24), event = c(1, 1, 0, 1, 0, 1),
      grp = c("a", "a", "a", "b", "b", "b"))
#> kmrec: 6 durations
#>  grp n events median
#>    a 3      2      8
#>    b 3      2     24
#> log-rank chi-square 2.469388 on 1 df, p 0.1160831
# repeat incidents at three places, watched to day 100
kmrec(c(2, 9, 30, 5, 70, 11, 12, 13),
      unit = rep(c("p", "q", "r"), c(3, 2, 3)), end = 100)$med
#>   grp n events median
#> 1 all 8      5     43
# durations tabulated with their counts
kmrec(c(3, 8, 12), event = c(1, 0, 1), w = c(4, 2, 5))$km
#>   grp time nrisk nevent ncens      surv        se        lo       hi    cumhaz
#> 1 all    3    11      4     0 0.6363636 0.1450407 0.4070976 0.994746 0.3636364
#> 2 all    8     7      0     2 0.6363636 0.1450407 0.4070976 0.994746 0.3636364
#> 3 all   12     5      5     0 0.0000000        NA        NA       NA 1.3636364
```

``` r

res <- kmrec(c(3, 8, 8, 12, 20, 24), event = c(1, 1, 0, 1, 0, 1),
             grp = c("a", "a", "a", "b", "b", "b"))
plot(res)
```

![](time-and-contagion_files/figure-html/kmrec-plot-1.png)

### Split-population (cure) model of recidivism

[`spcure()`](https://rootcoder007.github.io/crimlab/reference/spcure.md):
Asks two questions that an ordinary survival model runs together: what
share of people released will ever be reconvicted, and how soon those
who are reconvicted fail. A Kaplan-Meier curve of time to reconviction
levels off well above 0: many released people never fail, however long
they are followed.

``` r

set.seed(10)
n <- 600
prior <- rbinom(n, 1, 0.4)
fail <- rbinom(n, 1, plogis(-0.5 + 1.2 * prior))
tt <- ifelse(fail == 1, rweibull(n, 1.3, 300), Inf)
cens <- runif(n, 365, 1500)
r <- spcure(pmin(tt, cens), as.numeric(tt <= cens), data.frame(prior))
r
#> spcure: 600 people, weibull times; share who would ever fail 0.5268; log-likelihood -2343.2
#>   part        term        est         se         lo         hi          z            p
#>   fail (Intercept) -0.3366152 0.11268803 -0.5574797 -0.1157507 -2.9871424 2.815985e-03
#>   fail       prior  1.1306239 0.18545011  0.7671484  1.4940995  6.0966475 1.083160e-09
#>   time (Intercept)  5.7522378 0.06907445  5.6168543  5.8876212 83.2759080 0.000000e+00
#>   time       prior -0.0414838 0.09364132 -0.2250174  0.1420498 -0.4430074 6.577604e-01
#>  shape  log(shape)  0.3494171 0.04854205  0.2542765  0.4445578  7.1982364 6.099631e-13
```

``` r

plot(r)
```

![](time-and-contagion_files/figure-html/spcure-plot-1.png)

### Hypercube queue of patrol units

[`hypq()`](https://rootcoder007.github.io/crimlab/reference/hypq.md):
Larson’s hypercube model of patrol cars: calls arrive from each atom
(beat, reporting area) at rate `lam` and go to the first free unit in
the atom’s order of preference; each unit serves at rate `mu`. The state
is the set of busy units, 2^n states for `n` units, and the stationary
distribution is found exactly. From it come each unit’s workload (the
share of time busy), the share of calls each unit answers from each
atom, the probability that every unit is busy (a lost call, or with
`queue = "wait"` a call that waits; Larson’s infinite-line model, the
queue lumped into the all-busy state), the mean queue and wait, and with
travel times the mean response travel time. Whatever the orders, the
number of busy units follows Erlang’s loss or delay system. The noisy-OR
chance that patrols detect an event is
[`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md).

``` r

pref <- rbind(c(1, 2, 3), c(2, 1, 3), c(3, 2, 1), c(3, 1, 2))
tt <- matrix(c(2, 5, 8, 6, 3, 7, 9, 6, 2, 7, 8, 3), 3)
hypq(c(0.4, 0.7, 0.3, 0.6), pref, mu = 1.5, tt = tt)
#> hypq: 3 units, rho 0.4444444; P(all busy) 0.109215
#> workloads: 0.3722186 0.4025169 0.4129779
#> mean travel time 3.944009
```

``` r

res <- hypq(c(0.4, 0.7, 0.3, 0.6), pref, mu = 1.5, tt = tt)
plot(res)
```

![](time-and-contagion_files/figure-html/hypq-plot-1.png)

### Square-root law of response distance

[`sqrtlw()`](https://rootcoder007.github.io/crimlab/reference/sqrtlw.md):
Square-root law of response distance

``` r

sqrtlw(100, 4)
#> $dist
#> [1] 2.5
#> 
#> $const
#> [1] 0.5
#> 
#> $avail
#> [1] 4
#> 
#> $time
#> [1] NA
sqrtlw(100, 8, busy = 0.3, metric = "grid", speed = 0.5)
#> $dist
#> [1] 2.648109
#> 
#> $const
#> [1] 0.6266571
#> 
#> $avail
#> [1] 5.6
#> 
#> $time
#> [1] 5.296219
```

### Hot-spot dynamics: the Short-D’Orsogna-Brantingham model

[`sdbsim()`](https://rootcoder007.github.io/crimlab/reference/sdbsim.md):
Simulates the model of residential burglary of Short et al. (2008) on an
`n` by `n` grid of houses that wraps at its edges, so that burglaries
draw further burglaries (repeat and near-repeat victimisation). Each
site s has an attractiveness A_s = a0 + B_s, with B_s the dynamic part
`b`.

``` r

s <- sdbsim(20, 50, a0 = 1 / 30, omega = 1 / 15, eta = 0.03,
            gam = 0.02, theta = 0.5, seed = 1)
s
#> sdbsim: agent model, 20 x 20 grid, 50 steps; burglaries 392; mean attractiveness at the end 0.1493598
p <- sdbsim(16, 200, mode = "pde", eps = 2, dt = 0.05,
            rho = matrix(0.07, 16, 16))
range(p$b)
#> [1] 0.05691214 0.05691214
```

``` r

plot(p)
#> Warning in contour.default(x, y, z, add = TRUE, drawlabels = FALSE, col = "#636363", :
#> all z values are equal
```

![](time-and-contagion_files/figure-html/sdbsim-plot-1.png)

### Hot-spot threshold of the Short-D’Orsogna-Brantingham model

[`sdbthr()`](https://rootcoder007.github.io/crimlab/reference/sdbthr.md):
Hot-spot threshold of the Short-D’Orsogna-Brantingham model

``` r

sdbthr(a0 = 1, omega = 1, eps = 2, dif = 1, gam = 1, eta = 0.01)
#> sdbthr: steady b 2, rho 0.3333333; 3 eps dif rho = 2 against omega + eta A = 1.03
#> hot spots form; critical k 194
sdbthr(a0 = 1, omega = 1, eps = 0, dif = 1, gam = 1, eta = 0.01)$unstable
#> [1] FALSE
```

### ETAS: a self-exciting process with marks and the Omori law

[`etasf()`](https://rootcoder007.github.io/crimlab/reference/etasf.md):
Asks whether larger or more serious events (a magnitude, the number of
victims, the severity of an incident) set off more events after them,
and how slowly that effect fades.

``` r

x <- hwksim(c(log(0.3), 0.5, 0.6, 1), 800, kernel = "lomax", seed = 5)
etasf(x$t, 800)
#> etasf: 530 events in [0, 800]; no marks, alpha fixed at 0
#>             est         se
#> mu    0.3327782 0.08931391
#> k     0.4373506 0.87721720
#> alpha 0.0000000         NA
#> c     1.3824477 1.65692065
#> p     1.6791760 0.82290541
#> branching ratio 0.5167995; log-likelihood -724.0694, AIC 1456.139
```

### Multivariate Hawkes process: types that excite each other

[`mvhwk()`](https://rootcoder007.github.io/crimlab/reference/mvhwk.md):
Asks whether events of one kind raise the rate of events of another kind
soon after (retaliation between gangs, one crime type leading to
another).

``` r

a <- hwksim(c(log(0.3), 0.3, 1), 400, seed = 1)
b <- hwksim(c(log(0.2), 0.4, 1), 400, seed = 2)
d <- rbind(data.frame(t = a$t, type = "a"), data.frame(t = b$t, type = "b"))
d <- d[order(d$t), ]
mvhwk(d$t, d$type, 400)
#> mvhwk: 302 events of 2 types; beta 0.9417787, spectral radius 0.2974369
#> background rates:
#>         a         b 
#> 0.3202407 0.2003798 
#> excitation (row: triggered, column: triggering):
#>              a          b
#> a 2.794820e-01 0.06558192
#> b 5.088176e-09 0.29743689
```

### Space-time Hawkes process

[`sthwk()`](https://rootcoder007.github.io/crimlab/reference/sthwk.md):
Asks whether crimes come in near-repeat clusters: whether one event
raises the rate of events close to it in space and soon after it.

``` r

s <- hwksim(c(log(0.02), 0.5, 1), 100, win = c(0, 10, 0, 10),
            sigma = 0.3, seed = 3)
f <- sthwk(s$t, s$x, s$y, 100, win = c(0, 10, 0, 10))
f
#> sthwk: 343 events in [0, 100] over an area of 100
#>              est          se
#> mu    0.01908445 0.001555915
#> eta   0.45225241 0.042523094
#> beta  0.95205502 0.114791215
#> sigma 0.29276704 0.021369007
#> log-likelihood -1288.096
sthwk(s$t, s$x, s$y, 100, win = c(0, 10, 0, 10), par = f$par,
      at = data.frame(t = 50, x = 5, y = 5))$lam
#> [1] 0.01938062
```

### Aoristic weights

[`aorwt()`](https://rootcoder007.github.io/crimlab/reference/aorwt.md):
Spreads each event known only to have happened in an interval \[from,
to) with uniform density over that interval and counts each instant in
the bin of its local clock time (Ratcliffe 2002): with the defaults, the
168 hours of the week from Sunday 00:00. A change of clock (daylight
saving) moves the remaining time to the right hours: skipped hours get
nothing and a repeated hour gets both. Missing values follow stated
rules: an event with no `from` is left out; with no `to`, a reversed
interval or one shorter than `lo` seconds, its whole weight goes to the
start’s bin; one of at least `hi` seconds is spread evenly over all
bins.

``` r

f <- as.POSIXct(c("2024-03-04 22:00", "2024-03-05 09:30"), tz = "UTC")
t <- as.POSIXct(c("2024-03-05 02:00", "2024-03-05 10:30"), tz = "UTC")
a <- aorwt(f, t, bw = 3600, nb = 24, origin = 0)
a$tot
#>  [1] 0.25 0.25 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.50 0.50 0.00 0.00 0.00 0.00 0.00
#> [17] 0.00 0.00 0.00 0.00 0.00 0.00 0.25 0.25
```

### Kalman filter and smoother of a local level or local linear trend

[`kalfl()`](https://rootcoder007.github.io/crimlab/reference/kalfl.md):
Kalman filter and smoother of a local level or local linear trend

``` r

# monthly burglaries, with two months missing
y <- c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80)
k <- kalfl(y, h = 3)
k$par
#>       eps       eta 
#>  3.856923 19.212953
head(k$states)
#>   t  y     pred   predse      resid     filt      fse      smo      sse
#> 1 1 52       NA       NA         NA 52.00000 1.963905 51.58265 1.814565
#> 2 2 48 52.00000 5.189104 -0.7708460 48.57295 1.817820 49.50366 1.697492
#> 3 3 55 48.57295 5.135596  1.2514713 54.06012 1.814634 54.91504 1.696005
#> 4 4 61 54.06012 5.134469  1.3516251 59.98468 1.814566 59.90321 1.746936
#> 5 5 NA 59.98468 5.134445         NA 59.98468 4.744007 59.42781 3.354519
#> 6 6 58 59.98468 6.750961 -0.2939852 58.16796 1.878969 58.95240 1.746935
k$fc
#>   h       fc       se       lo       hi
#> 1 1 79.56491 5.134445 69.50158 89.62824
#> 2 2 79.56491 6.750961 66.33327 92.79655
#> 3 3 79.56491 8.049126 63.78891 95.34091
kalfl(y, "trend", var = c(9, 1, 0.1), h = 3)$fc
#>   h       fc       se       lo       hi
#> 1 1 81.57766 3.992888 73.75174 89.40358
#> 2 2 83.85578 4.485663 75.06404 92.64752
#> 3 3 86.13390 5.069486 76.19789 96.06991
# a large finite start variance instead of the exact diffuse one
kalfl(y, h = 3, init = "approx")$par
#>       eps       eta 
#>  3.856923 19.212953
try(kalfl(y, var = c(0, 1)))
#> Error : kalfl: `var` must be 2 numbers from 0, the first above 0.
```

### Spline regression: natural cubic, penalised B- or smoothing spline

[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md):
Fits a smooth curve of `y` on one `x` (offences on age, say, or a risk
on a score) by least squares, with pointwise standard errors and
intervals, and predicts it at new values.

``` r

# arrests by age: the age-crime curve
set.seed(4)
age <- runif(300, 12, 60)
y <- 40 * dgamma(age - 10, 3, 0.3) + rnorm(300, 0, 0.3)
s <- splfit(y, age, newx = c(15, 20, 30, 50))
s$pred
#>    x       fit         se           lo        hi
#> 1 15 2.6406272 0.06688542 2.5089941499 2.7722603
#> 2 20 2.2216473 0.04837211 2.1264491690 2.3168455
#> 3 30 0.7812105 0.04727443 0.6881726700 0.8742484
#> 4 50 0.1108229 0.05606040 0.0004938782 0.2211519
p <- splfit(y, age, "ps")
c(edf = p$edf, lambda = p$lambda)
#>        edf     lambda 
#> 14.9889734  0.3162278
try(splfit(y, age, "ps", newx = 70))
#> Error : splfit: `newx` must lie within the range of `x` for type "ps".
q <- splfit(y, age, "ss", newx = c(15, 70))
c(edf = q$edf, lambda = q$lambda)
#>       edf    lambda 
#> 17.119543  7.258604
```

### Cox proportional-hazards regression

[`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md):
How the hazard of an event (a first arrest, a reconviction, the end of a
placement, the disposition of a case) differs with covariates, with no
assumption about the shape of the hazard over time (Cox 1972).
[`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md)
maximises the partial likelihood with Efron’s or Breslow’s treatment of
tied event times, within strata when asked, for durations or for (start,
time\] intervals (left truncation, covariates that change over time),
with weights, and returns the coefficients and hazard ratios with their
intervals, the likelihood-ratio, score and Wald tests, a variance robust
to clustering, the baseline cumulative hazard, absolute risks by given
times, Schoenfeld residuals with the test of proportional hazards of
Grambsch and Therneau (1994), and Harrell’s concordance. With `coef`
(and `base`) nothing is estimated: a published model is applied to the
data as it stands, which is the external validation of a risk tool such
as OxRec (Fazel et al. 2016).

``` r

set.seed(4)
n <- 200
prior <- rbinom(n, 1, 0.4)
age <- round(runif(n, 18, 50))
tt <- rexp(n, 0.01 * exp(0.7 * prior - 0.03 * (age - 30)))
cens <- runif(n, 50, 400)
d <- data.frame(prior, age)
r <- coxphr(pmin(tt, cens), tt <= cens, d)
r
#> coxphr: 200 rows, 172 events; efron ties
#>   term         est          se         z            p        hr        lo        hi
#>  prior  0.50923951 0.158450325  3.213875 0.0013095675 1.6640252 1.2197947 2.2700377
#>    age -0.02898538 0.008487069 -3.415241 0.0006372568 0.9714307 0.9554052 0.9877249
#> log-likelihood -762.1275; likelihood-ratio chi-square 24.14475 on 2 df, p 5.715243e-06
#> concordance 0.6123231 (se 0.02431709); proportional hazards, global p 0.8933276
r$zph
#>     term       chisq df         p
#> 1  prior 0.006519646  1 0.9356453
#> 2    age 0.224515029  1 0.6356210
#> 3 GLOBAL 0.225603797  2 0.8933276
# the risk of an event within 100 and 200 days, 25 years old, a prior
coxphr(pmin(tt, cens), tt <= cens, d, at = c(100, 200),
       newx = data.frame(prior = 1, age = 25))$risk
#>   strata row time        lp      risk
#> 1    all   1  100 -0.215395 0.8885675
#> 2    all   1  200 -0.215395 0.9833033
# a published model applied as it stands: no refit
f <- coxphr(pmin(tt, cens), tt <= cens, d,
            coef = c(prior = 0.7, age = -0.03), at = 200)
f$conc
#>            c           se          con          dis          tie 
#> 6.117910e-01 2.424485e-02 1.135800e+04 7.156000e+03 2.800000e+02
head(f$risk)
#>   strata row time    lp      risk
#> 1    all   1  200 -1.26 0.7486539
#> 2    all   2  200 -1.29 0.7381837
#> 3    all   3  200 -0.99 0.8361759
#> 4    all   4  200 -0.90 0.8618368
#> 5    all   5  200 -0.20 0.9814235
#> 6    all   6  200 -0.60 0.9308725
try(coxphr(c(1, 2, 3), c(0, 0, 0), c(1, 2, 3)))
#> Error : coxphr: `event` has no events: every time is censored.
```

### Competing risks: cumulative incidence and Gray’s test

[`cmprk()`](https://rootcoder007.github.io/crimlab/reference/cmprk.md):
When a spell can end in several ways (a case by plea, verdict or
withdrawal; a release by rearrest, failure to appear or disposition; a
placement by return, transfer or discharge), the share that has ended in
one way by time t is that cause’s cumulative incidence. One minus a
Kaplan-Meier curve that treats the other endings as censoring overstates
it, because it describes a world in which the other endings cannot
happen.
[`cmprk()`](https://rootcoder007.github.io/crimlab/reference/cmprk.md)
gives the Aalen-Johansen estimate for every cause, by group, with its
standard error and interval, and Gray’s (1988) test that a cause’s
cumulative incidence is the same in every group.

``` r

set.seed(2)
n <- 300
bail <- rep(c("held", "released"), each = n / 2)
plea <- rexp(n, ifelse(bail == "held", 0.02, 0.01))
trial <- rexp(n, 0.004)
drop <- rexp(n, 0.006)
seen <- runif(n, 30, 365)
t <- pmin(plea, trial, drop, seen)
how <- c("plea", "trial", "withdrawn", "open")[
  apply(cbind(plea, trial, drop, seen), 1, which.min)
]
r <- cmprk(t, how, grp = bail, cens = "open")
r
#> cmprk: 300 times, 3 causes
#>       grp     cause   n events       cif
#>      held      plea 150     91 0.6592522
#>      held     trial 150     22 0.1617503
#>      held withdrawn 150     25 0.1789975
#>  released      plea 150     72 0.4857771
#>  released     trial 150     26 0.1937507
#>  released withdrawn 150     43 0.3204722
#> Gray's test between groups:
#>      cause      stat df           p
#>       plea 8.8738196  1 0.002892892
#>      trial 0.0351567  1 0.851267677
#>  withdrawn 2.5541909  1 0.110002114
op <- par(no.readonly = TRUE)
plot(r)
```

![](time-and-contagion_files/figure-html/cmprk-1.png)

``` r

par(op)
try(cmprk(c(1, 2), c("open", "open"), cens = "open"))
#> Error : cmprk: `cause` has no endings: every time is censored (open).
```

``` r

plot(r)
```

![](time-and-contagion_files/figure-html/cmprk-plot-1.png)

### Interrupted time series: segmented regression

[`itsreg()`](https://rootcoder007.github.io/crimlab/reference/itsreg.md):
Estimates how the level and the slope of a series changed at one or more
known dates (a policy, a reform, the start of the pandemic), with the
counterfactual the earlier trend implies, by segmented regression
(Wagner et al. 2002; Bernal, Cummins and Gasparrini 2017): least squares
with Newey-West standard errors, Prais-Winsten regression for
first-order autocorrelation, or a log-linear Poisson model with an
exposure for counts. A control series turns it into a comparative
interrupted time series. It does not choose the date (see
[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)),
and it does not model autocorrelation beyond these two corrections (see
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)).

``` r

y <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
       48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)
r <- itsreg(y, at = 12)
r
#> itsreg: 24 periods, least squares, Newey-West (lag 2); interruption after 12
#>     term      est      se    stat          p        lo       hi
#>  (const)  50.3180 0.93242  53.965 3.8515e-23  48.37300  52.2630
#>    trend   1.1818 0.10585  11.165 4.8066e-10   0.96103   1.4026
#>    level -15.7580 1.03010 -15.298 1.6738e-12 -17.90600 -13.6090
#>    slope  -1.8217 0.12108 -15.046 2.2757e-12  -2.07420  -1.5691
#> change against the earlier trend, k periods after:
#>  at  k     est     se      lo      hi          p
#>  12  1 -17.579 1.0309 -19.730 -15.429 2.2133e-13
#>  12 12 -37.618 1.7371 -41.241 -33.994 2.3552e-15
#> residuals: Durbin-Watson 3.473, Ljung-Box 25.2 on 4 df, p 4.59e-05
r$eff
#>   at  k       est       se        lo        hi            p
#> 1 12  1 -17.57925 1.030926 -19.72973 -15.42878 2.213285e-13
#> 2 12 12 -37.61772 1.737147 -41.24134 -33.99409 2.355209e-15
# counts with an exposure, and Prais-Winsten for the same series
itsreg(y, at = 12, mthd = "poisson", expo = rep(1000, 24))$eff
#>   at  k       est         se        lo        hi             p
#> 1 12  1 0.7294704 0.01897163 0.7028441 0.7571054  4.461558e-62
#> 2 12 12 0.4977037 0.02885075 0.4703413 0.5266580 3.213672e-129
itsreg(y, at = 12, mthd = "pw")$rho
#> [1] -0.7570061
op <- par(no.readonly = TRUE)
plot(r)
```

![](time-and-contagion_files/figure-html/itsreg-1.png)

``` r

par(op)
```

``` r

plot(r)
```

![](time-and-contagion_files/figure-html/itsreg-plot-1.png)

### Seasonal decomposition: classical and STL

[`sndcmp()`](https://rootcoder007.github.io/crimlab/reference/sndcmp.md):
Splits a monthly, quarterly, weekly or daily series into a trend, a
seasonal part and a remainder, and returns the seasonal figure, the
seasonally adjusted series and the strength of the trend and of the
seasonality. `mthd = "classical"` is the decomposition by moving
averages, as
[`stats::decompose()`](https://rdrr.io/r/stats/decompose.html);
`mthd = "stl"` is the seasonal-trend decomposition by loess of
Cleveland, Cleveland, McRae and Terpenning (1990), as
[`stats::stl()`](https://rdrr.io/r/stats/stl.html), with its robust
version for series with outliers.

``` r

x <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
d <- sndcmp(x, per = 4)
d$figure
#>   season     effect
#> 1      1 -0.5312500
#> 2      2  3.4687500
#> 3      3 -3.4479167
#> 4      4  0.5104167
d$strength
#>     trend  seasonal 
#> 0.9550205 0.9871101
# STL of a monthly series, robust to its outliers
s <- sndcmp(log(AirPassengers), mthd = "stl", ns = 13, robust = TRUE)
head(s$comp)
#>   t season        y    trend     seasonal   remainder adjusted
#> 1 1      1 4.718499 4.810856 -0.081504283 -0.01085290 4.800003
#> 2 2      2 4.770685 4.815553 -0.074224714  0.02935651 4.844909
#> 3 3      3 4.882802 4.820250  0.030356110  0.03219621 4.852446
#> 4 4      4 4.859812 4.824946 -0.009303519  0.04416955 4.869116
#> 5 5      5 4.795791 4.830249 -0.019342145 -0.01511632 4.815133
#> 6 6      6 4.905275 4.835552  0.099650291 -0.02992717 4.805624
op <- par(no.readonly = TRUE)
plot(s)
```

![](time-and-contagion_files/figure-html/sndcmp-1.png)

``` r

par(op)
```

``` r

plot(s)
```

![](time-and-contagion_files/figure-html/sndcmp-plot-1.png)

### Intermittent-demand forecasts: Croston, SBA and TSB

[`crstn()`](https://rootcoder007.github.io/crimlab/reference/crstn.md):
Forecasts of a count series with many zeros (rare offences, calls of a
rare type, seizures of one drug at one station) by Croston’s method, its
Syntetos-Boylan bias correction (SBA) and the Teunter-Syntetos-Babai
method (TSB), which also follows a falling chance of any demand.

``` r

y <- c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0)
crstn(y, a = 0.2, type = "sba", h = 3)
#> crstn: sba forecast 0.6631 a period (3 ahead); a = 0.2; in-sample mse 1.17
crstn(y, a = 0.2, b = 0.1, type = "tsb")
#> crstn: tsb forecast 0.5787 a period (1 ahead); a = 0.2, b = 0.1; in-sample mse 1.285
```

### Multiple change points in distribution by energy statistics

[`ediv()`](https://rootcoder007.github.io/crimlab/reference/ediv.md):
The e-divisive method of Matteson and James (2014): a nonparametric
hierarchical search for changes in the whole distribution of a series
(mean, spread or shape; one or several columns), each new change kept
only while a permutation test finds it significant.

``` r

set.seed(2)
x <- c(rnorm(60), rnorm(60, 0, 3), rnorm(60, 2))
e <- ediv(x, nperm = 99, seed = 1)
e
#> ediv: 2 changes in distribution (alpha = 1, 99 permutations, level 0.05, seed 1)
#>  start end  n
#>      1  60 60
#>     61 112 52
#>    113 180 68
plot(e)
```

![](time-and-contagion_files/figure-html/ediv-1.png)

``` r

plot(e)
```

![](time-and-contagion_files/figure-html/ediv-plot-1.png)

### Exponential smoothing state-space models with automatic selection

[`etsfit()`](https://rootcoder007.github.io/crimlab/reference/etsfit.md):
Fits the innovations state-space forms of exponential smoothing,
ETS(error, trend, season) with additive or multiplicative errors, no,
additive or damped trend and no, additive or multiplicative season, by
maximum likelihood, and picks the model with the least information
criterion, as in the automatic procedure of Hyndman and Khandakar
(2008); forecasts with simulated prediction intervals.

``` r

set.seed(1)
y <- 50 + 0.4 * (1:72) + 8 * sin(2 * pi * (1:72) / 12) + rnorm(72, 0, 2)
e <- etsfit(y, per = 12, h = 12, nsim = 200, seed = 1)
e
#> etsfit: ETS(A,A,A) chosen by aicc among 15 models; sigma2 = 4.59
#> alpha = 9.147e-11, beta = 9.144e-11, gamma = 3.269e-01, phi = 1.000e+00 
#>  h  mean    lo    hi
#>  1 84.55 80.65 89.07
#>  2 86.24 82.22 89.89
#>  3 89.28 84.91 93.53
#>  4 87.20 83.47 90.88
#>  5 84.41 80.41 87.74
#>  6 81.16 76.43 85.71
plot(e)
```

![](time-and-contagion_files/figure-html/etsfit-1.png)

``` r

plot(e)
```

![](time-and-contagion_files/figure-html/etsfit-plot-1.png)

### Multiple changes in mean by PELT

[`cpelt()`](https://rootcoder007.github.io/crimlab/reference/cpelt.md):
The exact penalised least-squares segmentation of a series into
stretches of constant mean (crime counts before and after a policy, a
patrol change, a recording change), found by the pruned exact linear
time (PELT) search of Killick, Fearnhead and Eckley (2012).

``` r

set.seed(1)
y <- c(rnorm(40, 10), rnorm(30, 14), rnorm(30, 11))
p <- cpelt(y)
p
#> cpelt: 2 changes in mean (pen = 9.21, s2 = 0.9479)
#>  start end  n  mean
#>      1  40 40 10.09
#>     41  70 30 14.24
#>     71 100 30 11.00
plot(p)
```

![](time-and-contagion_files/figure-html/cpelt-1.png)

``` r

plot(p)
```

![](time-and-contagion_files/figure-html/cpelt-plot-1.png)

### Transfer-function and intervention ARIMA models

[`tfarim()`](https://rootcoder007.github.io/crimlab/reference/tfarim.md):
The Box-Jenkins transfer-function model: a series driven by one or more
inputs through rational distributed lags (an intervention such as a new
law or a patrol change entered as a step or pulse, or a leading series
such as calls for service), plus ARIMA noise; fitted by conditional
least squares, with the estimated effect path of each input and
forecasts when future inputs are given.

``` r

set.seed(3)
n <- 120
st <- as.numeric(seq_len(n) >= 61)
u <- stats::filter(5 * st, 0.6, method = "recursive")
y <- 20 + u + stats::arima.sim(list(ar = 0.5), n)
m <- tfarim(y, st, tf = c(1, 0, 0), order = c(1, 0, 0),
            xnew = matrix(1, 6, 1))
m
#> tfarim: transfer-function model with ARIMA(1,0,0) noise, 1 input; sigma2 = 0.738 on 119 residuals
#>   term     est      se      z         p
#>  x1.w0  5.5428 0.61547  9.006 2.140e-19
#>  x1.d1  0.5630 0.04893 11.506 1.224e-30
#>     mu 19.9143 0.21952 90.718 0.000e+00
#>    ar1  0.4992 0.07992  6.246 4.209e-10
#>  h  mean     se    lo    hi
#>  1 32.62 0.8591 30.94 34.31
#>  2 32.61 0.9601 30.73 34.49
#>  3 32.61 0.9837 30.68 34.53
#>  4 32.60 0.9895 30.66 34.54
#>  5 32.60 0.9909 30.66 34.54
#>  6 32.60 0.9913 30.66 34.54
plot(m)
```

![](time-and-contagion_files/figure-html/tfarim-1.png)

``` r

plot(m)
```

![](time-and-contagion_files/figure-html/tfarim-plot-1.png)

## Counts over time and across categories

### ARIMA(1,1,1) forecast of a count series

[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md):
Fits ARIMA(1,1,1) to a series of counts (monthly incidents, calls for
service, admissions) by exact maximum likelihood, the Kalman filter on
the state-space form with the conditional-sum-of-squares fit as its
start, as [`stats::arima()`](https://rdrr.io/r/stats/arima.html) does by
default, and forecasts `h` periods ahead with their standard errors.

``` r

# 48 simulated months of counts
set.seed(1)
y <- rpois(48, 50 + 10 * sin(1:48 / 6))
arimfc(y, h = 6)$fc
#> [1] 61.03613 61.69301 61.79991 61.81731 61.82014 61.82060
```

### Seasonal ARIMA forecast with a hold-out check

[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md):
Fits SARIMA(p,d,q)(P,D,Q)\_s (by the method of
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md))
to all but the last `h` values of a count series, forecasts those `h`,
and scores the forecasts against them: the mean absolute percentage
error (each error over the larger of the count and 1) and the root mean
square error.

``` r

set.seed(1)
y <- rpois(60, 50 + 10 * sin(2 * pi * (1:60) / 12))
sarfc(y, h = 6)[c("mape", "rmse")]
#> $mape
#> [1] 16.91721
#> 
#> $rmse
#> [1] 9.036581
```

### Ornstein-Uhlenbeck (Langevin) fit and simulation of a count series

[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md):
Ornstein-Uhlenbeck (Langevin) fit and simulation of a count series

``` r

set.seed(1)
y <- rpois(200, 20)
ousim(y, npath = 20, days = 30)$q
#> [1] 12.07615 18.92129 24.61053
```

### Fokker-Planck evolution of a count density

[`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md):
The density of the Ornstein-Uhlenbeck process fitted as in
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
evolved by the Fokker-Planck equation dp/dt = -d/dx (theta (mu - x) p) +
(1/2) sigma^2 d^(2p/dx)2.

``` r

set.seed(1)
f <- fpdens(rpois(200, 20))
f$peak
#> [1] 19.71429
```

### Lotka-Volterra rates of a yearly count series

[`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md):
Lotka-Volterra rates of a yearly count series

``` r

lvfit(c(410, 455, 430, 470, 520, 498, 515), year = 2017:2023)$period
#> [1] 299.0938
```

### Correlation of counts per unit between categories

[`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md):
Counts the events of each category (offence type, call type) by unit
(neighbourhood, beat, district), over the union of the units with a 0
where a category has none, and gives the Pearson correlations of those
counts between every pair of categories: whether the same places score
high on both.

``` r

# simulated events of three categories in 20 areas
set.seed(1)
a <- sprintf("%02d", 1:20)
u <- list(theft = sample(a, 200, TRUE), assault = sample(a, 80, TRUE),
          fraud = sample(a, 50, TRUE))
catcor(u)$r
#>             assault       fraud       theft
#> assault  1.00000000 -0.39207576  0.06201737
#> fraud   -0.39207576  1.00000000 -0.05721296
#> theft    0.06201737 -0.05721296  1.00000000
```
