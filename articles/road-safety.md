# Road safety: exposure, screening and before-after

Traffic enforcement and road-safety analysis as in the AASHTO *Highway
Safety Manual* (1st ed., 2010: chapter 4 network screening, chapter 9
effectiveness evaluation, part C predictive method) and Lord, Qin and
Geedipally (2021, *Highway Safety Analytics and Modeling*, Elsevier:
crash-frequency models, before-after studies, hazardous-site
identification). Traffic volumes have the layout of the Ontario Ministry
of Transportation’s provincial volumes file (read by
[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md));
the rows here are synthetic.

## Exposure and design volumes

[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md):
vehicle-kilometres travelled per year VKT = AADT x length x days, MVKM =
VKT / 10^6, design-hour volume DHV = K AADT and its directional part K D
AADT, truck AADT = AADT x truck share; with collision counts n, the rate
per MVKM (and per million entering vehicles at intersections, HSM
equation 4-3).

``` r

trfx(aadt = c(19800, 5200), len = c(0.23, 4.1), year = c(1988, 2024),
     dhv = c(10, 12), dsplit = c(70, 55), trk = c(21.8, 8), n = c(3, 4))
#>    aadt  len days     vkt     mvkm dhvv   ddhv  aadtt      rate
#> 1 19800 0.23  366 1666764 1.666764 1980 1386.0 4316.4 1.7998949
#> 2  5200 4.10  366 7803120 7.803120  624  343.2  416.0 0.5126155
```

[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md):
growth of a station’s AADT by a log-linear trend, with a forecast.

``` r

g <- trfgr(c(19800, 20200, 22100, 23000, 23900), 1988:1992, h = 1995)
plot(g)
```

![](road-safety_files/figure-html/trfgr-1.png)

## Critical crash rate (HSM section 4.4.2)

[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md):
the reference rate R_a = sum n_i / sum M_i of the population of sites,
the critical rate R_c,i = R_a + P sqrt(R_a / M_i) + 1 / (2 M_i) with P
the one-sided normal quantile, and the sites whose rate exceeds it.

``` r

r <- crtrt(n = c(34, 12, 5, 20), expo = c(24.1, 10.9, 8.5, 21.3))
r
#>   grp  n expo      rate       ra       rc  flag     ratio       rel
#> 1 all 34 24.1 1.4107884 1.095679 1.467146 FALSE 0.9615870 1.2875928
#> 2 all 12 10.9 1.1009174 1.095679 1.663052 FALSE 0.6619861 1.0047810
#> 3 all  5  8.5 0.5882353 1.095679 1.745056 FALSE 0.3370867 0.5368683
#> 4 all 20 21.3 0.9389671 1.095679 1.492214 FALSE 0.6292445 0.8569728
plot(r)
```

![](road-safety_files/figure-html/crtrt-1.png)

## Severity weighting (HSM EPDO and RSI)

[`crsev()`](https://rootcoder007.github.io/crimlab/reference/crsev.md):
a severity-weighted index sum_k w_k n_k per unit; with the HSM’s
equivalent-property-damage-only weights (user supplied: the HSM’s are
derived from crash costs, which the package does not bundle) it is the
EPDO score of chapter 4.

``` r

d <- data.frame(site = rep(c("A", "B", "C"), each = 3),
                sev = rep(c("fatal_injury", "injury", "pdo"), 3),
                n = c(1, 6, 20, 0, 3, 30, 2, 9, 12), pop = 1)
e <- crsev(d$n, d$sev, c(fatal_injury = 100, injury = 10, pdo = 1),
           unit = d$site, pop = d$pop, base = 1)
e
#> crsev: severity-weighted counts and rates per 1e+05, index 100 at row 1
#>  unit count sev pop    rate    srate       idx
#>     A    27 180   1 2700000 18000000 100.00000
#>     B    33  60   1 3300000  6000000  33.33333
#>     C    23 302   1 2300000 30200000 167.77778
plot(e)
```

![](road-safety_files/figure-html/epdo-1.png)

## Safety performance function (Lord et al. chapter 3)

[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md):
a negative binomial (NB2) model of crash counts on log AADT and length,
the usual form of an SPF, N = exp(b0) AADT^b1 L; its overdispersion k is
what the empirical Bayes weight needs.

``` r

set.seed(4)
n <- 120
aadt <- round(exp(runif(n, log(2000), log(40000))))
len <- runif(n, 0.5, 5)
mu <- exp(-6.5 + 0.8 * log(aadt)) * len
y <- rnbinom(n, mu = mu, size = 2)
f <- nbreg(y, x = cbind(laadt = log(aadt)), expo = len)
f
#> $coef
#>          term        est        se         z            p         irr           lo
#> 1 (Intercept) -5.6556204 0.9674288 -5.846032 5.034359e-09 0.003497802 0.0005251923
#> 2       laadt  0.7094724 0.1030968  6.881611 5.917927e-12 2.032918423 1.6609775401
#>           hi
#> 1 0.02329551
#> 2 2.48814762
#> 
#> $alpha
#> [1] 0.6852877
#> 
#> $sealpha
#> [1] 0.1165063
#> 
#> $theta
#> [1] 1.459241
#> 
#> $setheta
#> [1] 0.2480868
#> 
#> $loglik
#> [1] -338.737
#> 
#> $llpois
#> [1] -524.8585
#> 
#> $lr
#> [1] 372.2431
#> 
#> $plr
#> [1] 3.039272e-83
#> 
#> $iter
#> [1] 13
#> 
#> $conv
#> [1] TRUE
#> 
#> $n
#> [1] 120
```

[`curepl()`](https://rootcoder007.github.io/crimlab/reference/curepl.md)
draws the cumulative-residual (CURE) plot of such a fit.

## Regression to the mean at selected sites (HSM part A; Lord et al. chapter 7)

[`rtmhs()`](https://rootcoder007.github.io/crimlab/reference/rtmhs.md):
sites selected because their count x1 is high fall back in the next
period even without treatment; the expected fall is estimated from the
gamma-Poisson (method of moments) model.

``` r

set.seed(5)
m <- rgamma(300, 2, 0.5)
rtmhs(rpois(300, m), rpois(300, m), cut = 8)
#>       nsel     change     mirror        sym     excess        low     lowsym 
#> 32.0000000 -2.4375000 -1.8529412 -2.1363636 -0.3011364  0.2093023  0.3125000
```

## Empirical Bayes expected crashes and before-after effectiveness (HSM chapter 9)

[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md):
with SPF predictions N_pred and overdispersion k, the weight w = 1 /
(1 + k sum N_pred) and the expected count N_exp = w N_pred + (1 - w)
N_obs; with an after period, the expected count without treatment is
N_exp,B x N_pred,A / N_pred,B, the odds ratio OR = (N_obs,A / N_exp,A) /
(1 + Var(N_exp,A) / N_exp,A^2), the effectiveness 100 (1 - OR) and its
standard error as in HSM appendix 9A.

``` r

d <- data.frame(site = rep(c("a", "b", "c"), each = 6),
                year = rep(2018:2023, 3),
                obs = c(9, 11, 10, 4, 3, 5, 2, 3, 1, 2, 2, 3,
                        6, 5, 7, 4, 4, 3),
                pred = c(rep(5, 6), rep(2, 6), rep(5, 6)))
b <- ebsafe(d$obs, d$pred, k = 0.3, site = d$site, year = d$year,
            after = d$year >= 2021)
b
#> ebsafe: empirical Bayes estimates of 3 sites
#>  site pred obs      w    eb    var  last  vlast excess pa xa   lam   vlam
#>     a   15  30 0.1818 27.27 22.314 9.091 2.4793 12.273 15 12 27.27 22.314
#>     b    6   6 0.3571  6.00  3.857 2.000 0.4286  0.000  6  7  6.00  3.857
#>     c   15  18 0.1818 17.45 14.281 5.818 1.5868  2.455 15 11 17.45 14.281
#> index of effectiveness 0.5822 (0.3295 to 0.835), 41.8% change
plot(b)
```

![](road-safety_files/figure-html/ebsafe-1.png)

The package’s tests check
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
on the HSM’s own sample problem (section 9.10); this vignette uses three
synthetic sites.

## Shrinking site counts for ranking (Lord et al. chapter 8)

[`ebshr()`](https://rootcoder007.github.io/crimlab/reference/ebshr.md):
empirical Bayes shrinkage of counts towards the gamma-Poisson mean
before ranking hazardous sites.

``` r

s <- ebshr(c(40, 12, 9, 25, 7, 31, 5, 18))
plot(s)
```

![](road-safety_files/figure-html/ebshr-1.png)
