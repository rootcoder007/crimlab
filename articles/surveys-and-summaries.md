# Surveys and summary statistics

Survey estimates with their design, and the summary statistics the rest
of the package is built on.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Surveys

### Design-based estimates from a complex survey

[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md):
Means, totals, proportions, ratios and variances from a stratified,
clustered, weighted sample (a victimisation survey, say), with standard
errors by linearisation that respect the design, by domain and with the
differences between domains; and a description of the design.

``` r

set.seed(1)
d <- data.frame(region = rep(c("north", "south"), each = 60),
                block = rep(1:12, each = 10),
                victim = rbinom(120, 1, rep(c(0.2, 0.35), each = 60)),
                w = runif(120, 50, 150))
svymx(d$victim, d$w, d$region, d$block, stat = "prop")
#> svymx: prop, 120 respondents, 2 strata, 12 first-stage units
#>  dom       est         se        lo        hi      cv   n df
#>  all 0.2518814 0.02405017 0.1982943 0.3054685 9.54821 120 10
svymx(d$victim, d$w, d$region, d$block, stat = "prop", by = d$region)$cmp
#>     dom      diff         se     stat            p
#> 1 south 0.2234697 0.04419731 5.056184 0.0004947409
```

``` r

res <- svymx(d$victim, d$w, d$region, d$block, stat = "prop")
plot(res)
```

![](surveys-and-summaries_files/figure-html/svymx-plot-1.png)

### Confidence interval of a survey proportion

[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md):
An interval for a proportion estimated from a complex survey, from the
estimate and its design-based standard error (those of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md),
say). The usual interval, the estimate plus and minus a multiple of its
standard error (Wald), is too narrow for a small sample or a proportion
near 0 or 1, and can leave the range 0 to 1; statistical agencies ask
for one of the three others here instead.

``` r

# 12% of 400 respondents, standard error 2.1 points, 38 design df
svypci(0.12, 0.021, 400, df = 38)
#>    est         lo      hi    neff
#> 1 0.12 0.08065552 0.16967 225.824
for (m in c("beta", "wilson", "logit", "wald")) {
  print(svypci(0.12, 0.021, 400, df = 38, method = m))
}
#>    est         lo      hi    neff
#> 1 0.12 0.08065552 0.16967 225.824
#>    est         lo        hi    neff
#> 1 0.12 0.08385073 0.1688613 225.824
#>    est         lo        hi    neff
#> 1 0.12 0.08355411 0.1694048 225.824
#>    est         lo        hi    neff
#> 1 0.12 0.07748772 0.1625123 225.824
# near 0 the Wald interval leaves the range; the others do not
svypci(0.01, 0.008, 400, df = 38, method = "wald")
#>    est           lo         hi     neff
#> 1 0.01 -0.006195153 0.02619515 145.8814
svypci(0.01, 0.008, 400, df = 38, method = "wilson")
#>    est          lo         hi     neff
#> 1 0.01 0.002272718 0.04287127 145.8814
try(svypci(1.2, 0.1, 400))
#> Error : svypci: `est` must be proportions, from 0 to 1.
```

### Release quality of a survey estimate

[`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md):
Grades an estimate by the rule of Health Canada’s guides to the Canadian
surveys of alcohol and drug use (Health Canada 2022, Table 1): by the
unweighted number of observations behind it and by its coefficient of
variation. `"acceptable"`: at least `nmin` observations with the
characteristic (and, for a proportion, at least `dmin` in the domain)
and a coefficient of variation of at most `cvlo` per cent. `"marginal"`:
the same counts and a coefficient above `cvlo` up to `cvhi`; to be
released with a warning. `"unacceptable"`: fewer observations, or a
coefficient above `cvhi`; not to be released.

``` r

svyqual(cv = c(8, 20, 40, 8, 8), n = c(120, 60, 30, 6, 40),
        d = c(900, 500, 300, 200, 45))
#> [1] "acceptable"   "marginal"     "unacceptable" "unacceptable" "unacceptable"
# a mean or a total: no denominator
svyqual(12, 35)
#> [1] "acceptable"
try(svyqual(-1, 10))
#> Error : svyqual: `cv` must be numbers from 0.
```

### Rao-Scott chi-square test for a survey table

[`rscchi()`](https://rootcoder007.github.io/crimlab/reference/rscchi.md):
The test of independence of two categorical variables in a two-way table
from a stratified, clustered and weighted sample (a victimisation or
justice survey, say), with Rao and Scott’s corrections for the design,
to go with the estimates of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
and the tables of
[`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md).
Pearson’s statistic on such data is too large: the design makes the cell
proportions vary more than simple random sampling, and the corrections
divide it by the design effects.

``` r

set.seed(1)
d <- data.frame(region = rep(c("north", "south"), each = 60),
                block = rep(1:12, each = 10),
                age = sample(c("young", "middle", "old"), 120, TRUE),
                w = runif(120, 50, 150))
d$victim <- rbinom(120, 1, ifelse(d$age == "young", 0.35, 0.2))
rscchi(d$age, d$victim, d$w, d$region, d$block)
#> rscchi: 3 x 2 table, 120 respondents, 2 strata, 12 first-stage units
#>     test  stat   df1   df2       p
#>  pearson 5.539 2.000    NA 0.06271
#>      rs1 3.254 2.000    NA 0.19650
#>      rs2 3.134 1.926    NA 0.19750
#>        f 1.627 1.926 19.26 0.22264
```

### Stratified random sample: allocation and draw

[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md):
Plans and draws a stratified random sample from a frame: the total
sample size `n` is shared out among the strata, then the units of each
stratum are drawn without replacement from a seed, so that the same seed
gives the same rows in R and on the command line. The result carries the
columns that
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
takes for its `w`, `strata` and `fpc` arguments.

``` r

# a frame of 900 addresses in three districts
set.seed(3)
fr <- data.frame(dist = rep(c("east", "north", "west"), c(500, 300, 100)),
                 victim = rbinom(900, 1, rep(c(0.1, 0.2, 0.4),
                                             c(500, 300, 100))))
s <- strsmp(fr$dist, 90, seed = 11)
s$alloc
#>   stratum   N  x  n   f  w
#> 1    east 500 50 50 0.1 10
#> 2   north 300 30 30 0.1 10
#> 3    west 100 10 10 0.1 10
# Neyman allocation, from guessed standard deviations
strsmp(fr$dist, 90, "neyman", sd = c(0.3, 0.4, 0.49), seed = 11)$alloc
#>   stratum   N        x  n         f         w
#> 1    east 500 42.31975 42 0.0840000 11.904762
#> 2   north 300 33.85580 34 0.1133333  8.823529
#> 3    west 100 13.82445 14 0.1400000  7.142857
# the drawn rows into svymx()
d <- s$draw
svymx(fr$victim[d$row], d$w, d$stratum, fpc = d$fpc, stat = "prop")
#> svymx: prop, 90 respondents, 3 strata, 90 first-stage units
#>  dom       est         se        lo        hi       cv  n df
#>  all 0.1777778 0.03772743 0.1027904 0.2527651 21.22168 90 87
try(strsmp(fr$dist, 2000))
#> Error : strsmp: `n` must be at most 900, the units of the frame.
```

``` r

res <- svymx(fr$victim[d$row], d$w, d$stratum, fpc = d$fpc, stat = "prop")
plot(res)
```

![](surveys-and-summaries_files/figure-html/strsmp-plot-1.png)

### Cluster and two-stage sample, with its design effect

[`clssmp()`](https://rootcoder007.github.io/crimlab/reference/clssmp.md):
Draws a sample of clusters (blocks, schools, police divisions) from a
frame of units, then units within each drawn cluster, from a seed, so
that the same seed gives the same rows in R and on the command line; and
gives the design effect of the clustering for an intracluster
correlation. The result carries the columns that
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
takes for its `w`, `psu` and `fpc` arguments.

``` r

# 40 blocks of 10 to 60 households
set.seed(5)
fr <- data.frame(block = rep(sprintf("b%02d", 1:40),
                             sample(10:60, 40, TRUE)))
fr$victim <- rbinom(nrow(fr), 1, 0.15)
s <- clssmp(fr$block, 8, m = 5, size = "pps", rho = 0.05, seed = 2)
s$clus
#>   psu  M       pi1 m        pi2
#> 1 b04 20 0.1206637 5 0.25000000
#> 2 b09 28 0.1689291 5 0.17857143
#> 3 b14 25 0.1508296 5 0.20000000
#> 4 b19 31 0.1870287 5 0.16129032
#> 5 b24 60 0.3619910 5 0.08333333
#> 6 b29 32 0.1930618 5 0.15625000
#> 7 b33 25 0.1508296 5 0.20000000
#> 8 b38 29 0.1749623 5 0.17241379
s$des
#>   clusters  n mbar  rho deff     neff df
#> 1        8 40    5 0.05  1.2 33.33333  7
e <- clssmp(fr$block, 10, frac = 0.2, seed = 2)
d <- e$draw
svymx(fr$victim[d$row], d$w, psu = d$psu, fpc = d$fpc, stat = "prop")
#> svymx: prop, 64 respondents, 1 strata, 10 first-stage units
#>  dom       est         se         lo        hi       cv  n df
#>  all 0.2011106 0.04780045 0.09297844 0.3092427 23.76824 64  9
try(clssmp(fr$block, 8, m = 5, frac = 0.5))
#> Error : clssmp: give `m` or `frac`, not both.
```

``` r

res <- svymx(fr$victim[d$row], d$w, psu = d$psu, fpc = d$fpc, stat = "prop")
plot(res)
```

![](surveys-and-summaries_files/figure-html/clssmp-plot-1.png)

### Join the household, person and incident files of the NCVS

[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md):
The National Crime Victimization Survey (NCVS) of the United States
comes as three files: one record per household per interview, one per
person aged 12 or older per interview, one per victimisation reported. A
household is identified by `IDHH`, a person by `IDPER`, and an interview
(a reporting period: households are interviewed every six months for
three years) by `YEARQ`, the year and quarter; a household or person
record is unique only with `YEARQ` (Shook-Sa, Couzens and Berzofsky
2015, section 1).
[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)
joins them at the unit asked for and attaches the weights of that unit
under plain names, with the series count of the Bureau of Justice
Statistics (BJS).

``` r

hh <- data.frame(IDHH = c("h1", "h2"), YEARQ = 2022.1,
                 WGTHHCY = c(1500, 1700))
per <- data.frame(IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p2", "p3"),
                  YEARQ = 2022.1, WGTPERCY = c(1400, 1600, 1800))
inc <- data.frame(
  IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p1", "p3"),
  YEARQ = 2022.1, WGTVICCY = c(2800, 2800, 3600),
  V4016 = c(1, 12, 1), V4017 = c("(1) 1-5 incidents", "(2) 6 or more",
  "(1) 1-5 incidents"), V4018 = c(NA, "(1) Similar", NA),
  V4019 = c(NA, "(2) No (is a series)", NA), V4529 = c(17, 20, 56)
)
ncvjn(inc, per, hh)
#>   IDHH IDPER  YEARQ WGTVICCY V4016             V4017       V4018                V4019
#> 1   h1    p1 2022.1     2800     1 (1) 1-5 incidents        <NA>                 <NA>
#> 2   h1    p1 2022.1     2800    12     (2) 6 or more (1) Similar (2) No (is a series)
#> 3   h2    p3 2022.1     3600     1 (1) 1-5 incidents        <NA>                 <NA>
#>   V4529 wvic nser  wser WGTPERCY wper WGTHHCY  whh
#> 1    17 2800    1  2800     1400 1400    1500 1500
#> 2    20 2800   10 28000     1400 1400    1500 1500
#> 3    56 3600    1  3600     1800 1800    1700 1700
ncvjn(inc, per, hh, unit = "person")
#>   IDHH IDPER  YEARQ WGTPERCY wper nvic   vwt WGTHHCY  whh year
#> 1   h1    p1 2022.1     1400 1400   11 30800    1500 1500 2022
#> 2   h1    p2 2022.1     1600 1600    0     0    1500 1500 2022
#> 3   h2    p3 2022.1     1800 1800    1  3600    1700 1700 2022
try(ncvjn(inc, unit = "person"))
#> Error : ncvjn: `per` is needed for unit "person".
```

### Victimisation rates and totals from the NCVS, the way BJS computes them

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md):
The rate of a type of crime per 1,000 persons aged 12 or older (personal
crimes) or per 1,000 households (property crimes), or the number of
victimisations, by collection year (or pooled years) and by a
characteristic of the victim, with standard errors that respect the
survey’s design, intervals and the reliability flag of the Bureau of
Justice Statistics (BJS).

``` r

set.seed(3)
np <- 400
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(c(2009.1, 2010.1), each = np / 2),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 60)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(c(1:23, 31:59), 60, TRUE), V4022 = 3
)
# the rate per 1,000 with the log interval, which stays above 0
ncvrt(inc, pop, "violent")
#>   year      rate       se        lo       hi       cv nvic   n        N df  flag
#> 1 2009 194.26009 45.68538 115.02993 328.0623 23.51764   18 200 237418.0 10 FALSE
#> 2 2010  75.88185 23.25769  38.33088 150.2197 30.64987    7 200 241153.9 10  TRUE
ncvrt(inc, pop, "violent", by = "V3018", year = 2010)
#>   year      group     rate       se       lo       hi       cv nvic   n        N df
#> 1 2010   (1) Male 53.35769 36.99891 11.38160 250.1444 69.34129    2  97 116430.4 10
#> 2 2010 (2) Female 96.90835 46.46656 33.29462 282.0644 47.94897    5 103 124723.4 10
#>   flag
#> 1 TRUE
#> 2 TRUE
# the two years pooled, the number of victimisations by replication
ncvrt(inc, pop, "violent", est = "total", pool = 2009:2010, var = "brr")
#>        pool    total      se       lo       hi      cv nvic   n        N df  flag
#> 1 2009-2010 64420.04 15209.7 38067.34 109015.8 23.6102   25 400 478571.9 10 FALSE
# the percentage of persons victimised, and the method before 2023
ncvrt(inc, pop, "violent", est = "prev", year = 2010)
#>   year     prev       se       lo       hi       cv      rse    vict      sev nvic   n
#> 1 2010 7.588185 2.234047 3.880916 14.30962 29.44113 11.41758 18299.2 5670.357    7 200
#>          N df flag
#> 1 241153.9 10 TRUE
ncvrt(inc, pop, "violent", est = "prev", year = 2010, prev = "old")
#>   year     prev       se       lo       hi       cv      rse     vict      sev nvic   n
#> 1 2010 3.794092 1.162884 1.902301 7.424829 30.64987 9.368107 9149.601 2835.178    7 200
#>          N df flag
#> 1 241153.9 10 TRUE
try(ncvrt(inc, pop, "burglary"))
#> Error : ncvrt: `pop` has no column WGTHHCY.
```

### Percentages of NCVS victimisations with a characteristic

[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md):
The percentage of the victimisations of a type of crime that have a
characteristic (reported to the police, committed with a weapon), by
collection year (or pooled years) and by a characteristic of the victim,
with its Taylor or replication standard error, the logit interval and
the reliability flag of the Bureau of Justice Statistics.

``` r

set.seed(3)
np <- 400
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = 2010.1, WGTPERCY = runif(np, 800, 1600),
  V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 80)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = 2010.1,
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 80, TRUE), V4022 = 3,
  V4399 = sample(c("(1) Yes", "(2) No"), 80, TRUE)
)
# the percentage of violent victimisations reported to the police
ncvpc(inc, pop, "V4399", 1)
#>   year       pc       se       lo       hi       cv      rse nvic df  flag  zero
#> 1 2010 60.35433 4.973118 48.92915 70.75144 8.239869 13.55822   80 10 FALSE FALSE
ncvpc(inc, pop, "V4399", 1, by = "V3018")
#>   year      group       pc       se       lo       hi       cv      rse nvic df  flag
#> 1 2010   (1) Male 67.61116 7.507581 49.30188 81.75514 11.10406 20.56096   36 10 FALSE
#> 2 2010 (2) Female 54.30115 8.133991 36.40384 71.15293 14.97941 22.72913   44 10 FALSE
#>    zero
#> 1 FALSE
#> 2 FALSE
# every code of the column in one call
ncvpc(inc, pop, "V4399", val = NULL)
#>   year val       pc       se       lo       hi        cv      rse nvic df  flag  zero
#> 1 2010   1 60.35433 4.973118 48.92915 70.75144  8.239869 13.55822   80 10 FALSE FALSE
#> 2 2010   2 39.64567 4.973118 29.24856 51.07085 12.543914 13.55822   80 10 FALSE FALSE
```

### Test of the difference between two NCVS estimates

[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md):
Whether two victimisation rates, totals, prevalences, numbers of
incidents or percentages of the National Crime Victimization Survey
differ: two years, two poolings of years, or two groups of victims in
the same years, with the covariance of the two estimates taken from the
design.

``` r

set.seed(3)
np <- 600
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(c(2004.1, 2005.1, 2011.1), each = np / 3),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 90)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
)
# 2004 and 2005 share their first-stage units; 2011 is independent
ncvdf(inc, pop, 2004, 2005)
#>      a    b       ea      sea       eb      seb      diff       se        z         p
#> 1 2004 2005 276.5393 48.39636 357.8399 28.85422 -81.30059 62.45413 1.301765 0.1929968
ncvdf(inc, pop, c(2004, 2005), 2011, est = "total")
#>           a    b       ea      sea       eb      seb     diff       se        z
#> 1 2004-2005 2011 151949.9 11691.45 67587.41 16121.57 84362.47 19914.69 4.236192
#>              p
#> 1 2.273419e-05
ncvdf(inc, pop, 2004, 2011, est = "prev")
#>      a    b       ea      sea       eb      seb      diff       se          z         p
#> 1 2004 2011 27.65393 4.063088 27.39336 5.410231 0.2605733 6.766039 0.03851194 0.9692795
ncvdf(inc, pop, 2011, 2011, by = "V3018",
      grp = c("(1) Male", "(2) Female"))
#>      a    b       ga         gb       ea      sea       eb      seb    diff       se
#> 1 2011 2011 (1) Male (2) Female 321.0073 88.24864 221.2568 61.83569 99.7505 90.24824
#>         z         p
#> 1 1.10529 0.2690339
```

### NCVS standard errors from generalised variance functions

[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md):
The standard error, interval and relative standard error of a published
victimisation total, percentage or rate of the National Crime
Victimization Survey from the parameters of its generalised variance
functions (GVFs), single-year or pooled, and the GVF test of the
difference between two estimates. It works on summary numbers: no
microdata.

``` r

# violent victimisations in 2012, the overall personal-crime parameters
ncvgvf(6842593, a = -0.00025343, b = 6439, c = 3.704)
#>       est           a    b     c       se      lo      hi       cv
#> 1 6842593 -0.00025343 6439 3.704 313834.1 6254326 7486191 4.586479
# 2011 against 2012, two consecutive years: rho = 0.11
ncvgvf(c(5812523, 6842593), a = c(-0.00060211, -0.00025343),
       b = c(2439, 6439), c = c(9.511, 3.704), test = TRUE, rho = 0.11)
#>        ea      sea      eb      seb     diff       se        z          p
#> 1 5812523 356534.3 6842593 313834.1 -1030070 448321.5 2.297614 0.02158374
# household burglaries of 2010 to 2012, pooled
ncvgvf(10554559, a = list(c(-0.00020353, -0.00028723, -0.00020722)),
       b = list(c(2450, 4182, 2345)), c = list(c(2.035, 2.809, 2.116)),
       rhoy = 0.14)
#>        est             a        b        c       se      lo       hi      cv
#> 1 10554559 -9.564911e-05 3690.544 1.651992 291449.3 9998512 11141530 2.76136
# the rate of simple assault in 2012 per 1,000 persons
ncvgvf(18.2, 261996322, b = 6439, c = 3.704, est = "rate")
#>    est a    b     c        se      lo       hi      cv
#> 1 18.2 0 6439 3.704 0.9618827 16.4091 20.18636 5.28507
# the same from the bundled tables
ncvgvf(6842593, year = 2012, set = "person")
#>       est           a    b     c       se      lo      hi       cv
#> 1 6842593 -0.00025343 6439 3.704 313834.1 6254326 7486191 4.586479
ncvgvf(c(5812523, 6842593), year = 2011:2012, set = "person",
       crime = "violent", test = TRUE)
#>        ea      sea      eb      seb     diff       se        z          p
#> 1 5812523 356534.3 6842593 313834.1 -1030070 448321.5 2.297614 0.02158374
ncvgvf(10554559, year = list(2010:2012), set = "property",
       crime = "burglary")
#>        est             a        b        c       se      lo       hi      cv
#> 1 10554559 -9.564911e-05 3690.544 1.651992 291449.3 9998512 11141530 2.76136
head(ncvgvf(table = TRUE)$par)
#>   year      set           a    b     c
#> 1 1993   person -0.00042893 6085 5.818
#> 2 1993     pdom -0.00073642 3923 9.934
#> 3 1993 property -0.00034948  838 3.406
#> 4 1993  propdom -0.00033613 2011 3.019
#> 5 1994   person -0.00040854 2864 5.768
#> 6 1994     pdom -0.00051953 2838 7.021
```

### NCVS estimates for states and other areas, with BJS’s evaluation criteria

[`ncvst()`](https://rootcoder007.github.io/crimlab/reference/ncvst.md):
Victimisation rates, totals or percentages of the National Crime
Victimization Survey (NCVS) for each area of a column of the caller’s
file (a state, or any other area), pooled over years, with Taylor
standard errors, the evaluation criteria of the Bureau of Justice
Statistics (BJS) for state-level estimates, a verdict per area, the
mitigation the guide recommends, and the tests of differences between
areas and over time: the method of the guide of Moore and Berzofsky
(2023), which accompanies *Criminal Victimization in the 22 Largest
States, 2017-2019* (Kena and Morgan 2023).

``` r

set.seed(4)
np <- 720
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(2017:2019 + 0.1, each = np / 3),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:6, length.out = np),
  V2118 = rep(1:2, each = 6, length.out = np),
  AREA = rep(c("A", "B", "C"), each = 12, length.out = np)
)
v <- sample(np, 90)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
)
# the three years pooled, one rate per area, with the criteria
r <- ncvst(inc, pop, "AREA")
r$est[, c("group", "rate", "se", "cv", "nvic", "top", "vrd", "mit")]
#>   group     rate       se       cv nvic      top  vrd mit
#> 1     A 233.2455 64.06382 27.46626   28 4.727483 none    
#> 2     B 301.0760 37.32395 12.39685   35 3.688316 none    
#> 3     C 233.0524 40.07252 17.19464   27 4.724789 none
# with the coverage and response of two subdomains, and the tests
cov <- data.frame(area = c("A", "A", "B"), sub = c("male", "female",
                  "male"), wt = c(95, 120, 99), ctl = 100)
rsp <- data.frame(area = "A", var = "sex", lvl = c("male", "female"),
                  elig = c(50, 50), resp = c(30, 40))
r <- ncvst(inc, pop, "AREA", cov = cov, rsp = rsp, rbmax = 10,
           test = TRUE)
r$est[, c("group", "cov", "rr", "rb", "vrd", "mit", "asd")]
#>   group   cov   rr   rb     vrd                mit                     asd
#> 1     A  TRUE TRUE TRUE caution collapse > exclude 2.1 2.2 2.3 2.4 2.5 2.6
#> 2     B FALSE   NA   NA    none                            2.1 2.4 2.5 2.6
#> 3     C    NA   NA   NA    none                                2.4 2.5 2.6
r$rsp
#>   area var    lvl elig resp rr code   rrf       pr ps        rb  rbf
#> 1    A sex   male   50   30 60    3  TRUE 42.85714 50 -14.28571 TRUE
#> 2    A sex female   50   40 80    5 FALSE 57.14286 50  14.28571 TRUE
r$cmp
#>           a         b ga gb       ea      sea       eb      seb        diff       se
#> 1 2017-2019 2017-2019  A  B 233.2455 64.06382 301.0760 37.32395 -67.8304734 84.32226
#> 2 2017-2019 2017-2019  A  C 233.2455 64.06382 233.0524 40.07252   0.1931799 61.06700
#> 3 2017-2019 2017-2019  B  C 301.0760 37.32395 233.0524 40.07252  68.0236533 52.15574
#>              t df         p
#> 1 -0.804419493  6 0.4518421
#> 2  0.003163408  6 0.9975785
#> 3  1.304240884  6 0.2399466
# 2017-2018 against 2018-2019 within each area, on the stacked file
ncvst(inc, pop, "AREA", pool = list(2017:2018, 2018:2019),
      test = TRUE)$cmp
#>           a         b ga gb       ea      sea       eb      seb       diff        se
#> 1 2017-2018 2017-2018  A  B 271.3080 86.42299 288.1205 62.08435 -16.812558 117.12012
#> 2 2017-2018 2017-2018  A  C 271.3080 86.42299 262.9216 42.09950   8.386342  68.23129
#> 3 2017-2018 2017-2018  B  C 288.1205 62.08435 262.9216 42.09950  25.198900  83.99619
#> 4 2018-2019 2018-2019  A  B 242.6134 65.44076 296.3214 53.47715 -53.707989 102.52392
#> 5 2018-2019 2018-2019  A  C 242.6134 65.44076 237.1889 62.59266   5.424521  77.50088
#> 6 2018-2019 2018-2019  B  C 296.3214 53.47715 237.1889 62.59266  59.132511  68.14324
#> 7 2017-2018 2018-2019  A  A 271.3080 86.42299 242.6134 65.44076  28.694596  30.67757
#> 8 2017-2018 2018-2019  B  B 288.1205 62.08435 296.3214 53.47715  -8.200836  62.34796
#> 9 2017-2018 2018-2019  C  C 262.9216 42.09950 237.1889 62.59266  25.732775  55.40823
#>             t df         p
#> 1 -0.14354969  6 0.8905559
#> 2  0.12291050  6 0.9061917
#> 3  0.30000050  6 0.7742989
#> 4 -0.52385812  6 0.6191557
#> 5  0.06999303  6 0.9464737
#> 6  0.86776777  6 0.4188706
#> 7  0.93536076  6 0.3857026
#> 8 -0.13153336  6 0.8996531
#> 9  0.46442154  6 0.6587197
```

### Plots of NCVS estimates: trends and comparisons of methods

[`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md):
Two plots of the results of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
and
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md):
the estimates over the years with their intervals, the figure of BJS’s
bulletins, and the comparison of two methods’ relative standard errors
or p-values against the line of equality, the figure of the evaluation
of direct variance estimation.

``` r

set.seed(3)
np <- 600
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(2009:2011 + 0.1, each = np / 3),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 90)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
)
r <- ncvrt(inc, pop, by = "V3018")
ncvplt(r)
```

![](surveys-and-summaries_files/figure-html/ncvplt-1.png)

``` r

# Taylor against replication, as in exhibit 2.3A
ncvplt(r, ncvrt(inc, pop, by = "V3018", var = "brr"), type = "cmp")
```

![](surveys-and-summaries_files/figure-html/ncvplt-2.png)

### Survey estimates and variances from replicate weights

[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md):
Means, totals, proportions, ratios and quantiles from a survey whose
file carries replicate weights (bootstrap, mean bootstrap, balanced
repeated replication, Fay’s method, jackknife) in place of strata and
first-stage units, by domain and with the differences and ratios between
domains; or from strata and first-stage units, by the stratified
jackknife. It does not make bootstrap or balanced replicates,
post-stratify, or test more than two domains at once.

``` r

set.seed(1)
n <- 200
d <- data.frame(id = 1:n, use = rbinom(n, 1, 0.3), w = runif(n, 50, 150),
                sex = rep(c("f", "m"), n / 2))
# 40 bootstrap replicates: rescaled resampling of the respondents
bw <- vapply(1:40, function(r) {
  d$w * tabulate(sample(n, n - 1, TRUE), n) * n / (n - 1)
}, numeric(n))
svyrep(d$use, d$w, bw, stat = "prop", ci = "logit")
#> svyrep: prop, 40 replicates (boot, mean = 1)
#>  dom       est         se        lo        hi       cv  n   d df nrep       qual
#>  all 0.3067476 0.03557094 0.2398125 0.3829538 11.59616 62 200 39   40 acceptable
#> note: `mean = 1`: the replicates were read as an ordinary bootstrap; mean bootstrap weights, each the mean of C samples, need `mean = C`, or the standard errors are too small by sqrt(C)
# the rates of two domains, their difference and their ratio
svyrep(d$use, d$w, bw, stat = "prop", by = d$sex)$cmp
#>   dom        diff         se       stat         p    ratio       rlo      rhi
#> 1   m -0.05043959 0.06630564 -0.7607134 0.4514033 0.847972 0.5498448 1.307745
# mean bootstrap weights (each the mean of 12 samples) need mean = 12;
# here in a table of their own, matched by an identifier
mb <- data.frame(id = rev(d$id), (bw[n:1, ] - d$w[n:1]) / sqrt(12) +
                   d$w[n:1])
svyrep(d$use, d$w, mb, stat = "prop", mean = 12, id = d$id)$est
#>   dom       est         se        lo        hi       cv  n   d df nrep       qual
#> 1 all 0.3067476 0.03523944 0.2354691 0.3780261 11.48809 62 200 39   40 acceptable
# an agency's release rule: at least 30 in the denominator
svyrep(d$use, d$w, bw, stat = "prop", by = d$sex, dmin = 30)$est
#>   dom       est         se        lo        hi       cv  n   d df nrep       qual
#> 1   f 0.3317783 0.05107505 0.2284693 0.4350874 15.39433 34 100 39   40 acceptable
#> 2   m 0.2813387 0.04599505 0.1883050 0.3743725 16.34864 28 100 39   40 acceptable
# no replicates: the jackknife from strata and first-stage units
st <- rep(1:4, each = 50)
ps <- rep(1:20, each = 10)
svyrep(d$use, d$w, strata = st, psu = ps)$est
#>   dom       est         se        lo        hi       cv   n  d df nrep       qual
#> 1 all 0.3067476 0.03295474 0.2368867 0.3766086 10.74328 200 NA 16   20 acceptable
try(svyrep(d$use, d$w))
#> Error : svyrep: give `rep`, the replicate weights, or `strata` or `psu`, from which the jackknife is built.
```

### Regression with design-based standard errors

[`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md):
Linear, logistic and Poisson regression on a weighted, stratified,
clustered sample: the coefficients solve the weighted estimating
equations and their standard errors respect the design, by linearisation
over strata and first-stage units or from replicate weights; with Wald
tests of each term. It gives no model-based (likelihood) standard
errors, dispersion estimate, likelihood-ratio test or prediction, and
takes the first stage of the design only.

``` r

set.seed(1)
n <- 240
d <- data.frame(region = rep(c("north", "south"), each = n / 2),
                block = rep(1:24, each = 10),
                age = round(runif(n, 18, 80)),
                sex = sample(c("f", "m"), n, TRUE),
                w = runif(n, 50, 150))
d$victim <- rbinom(n, 1, plogis(-0.5 - 0.02 * (d$age - 40)))
svyglr(d$victim, d[c("age", "sex")], d$w, d$region, d$block,
       fam = "binomial")
#> svyglr: binomial, 240 respondents, 22 degrees of freedom (taylor)
#>         term      est       se       t        p       lo        hi     or
#>  (Intercept)  0.46406 0.357049  1.2997 0.207153 -0.27641  1.204537 1.5905
#>          age -0.02154 0.006688 -3.2203 0.003939 -0.03541 -0.007667 0.9787
#>         sexm  0.03338 0.298216  0.1119 0.911879 -0.58508  0.651847 1.0339
#>  term q     chi2        f df2        p
#>   age 1 10.37052 10.37052  22 0.003939
#>   sex 1  0.01253  0.01253  22 0.911879
# the same by the stratified jackknife
svyglr(d$victim, d[c("age", "sex")], d$w, d$region, d$block,
       fam = "binomial", type = "jkn")$coef
#>                    term         est          se          t           p          lo
#> (Intercept) (Intercept)  0.46406233 0.361851278  1.2824670 0.213027678 -0.28637129
#> age                 age -0.02153610 0.006806814 -3.1639037 0.004498329 -0.03565257
#> sexm               sexm  0.03338492 0.301439485  0.1107516 0.912817459 -0.59176231
#>                       hi        or
#> (Intercept)  1.214495950 1.5905221
#> age         -0.007419635 0.9786941
#> sexm         0.658532147 1.0339484
try(svyglr(d$victim, d["age"], d$w, d$region, d$region))
#> Error : svyglr: a stratum has one first-stage unit: its variance cannot be estimated.
```

### Directly standardised rates from a survey

[`svystd()`](https://rootcoder007.github.io/crimlab/reference/svystd.md):
Rates, proportions or means standardised to a fixed distribution of a
standardising variable (age bands, say), by group, with standard errors
that respect the design (linearisation over strata and first-stage
units, or replicate weights), and the difference and the ratio of each
group’s standardised rate to a reference group’s. It does no indirect
standardisation, takes the standard shares as known, and gives Student
intervals, not the gamma intervals used for rare events.

``` r

set.seed(1)
n <- 400
d <- data.frame(region = rep(c("north", "south"), each = n / 2),
                block = rep(1:40, each = 10),
                age = sample(c("18-34", "35-64", "65+"), n, TRUE),
                sex = sample(c("f", "m"), n, TRUE),
                w = runif(n, 50, 150))
d$victim <- rbinom(n, 1, ifelse(d$age == "18-34", 0.3, 0.15))
std <- c("18-34" = 0.3, "35-64" = 0.5, "65+" = 0.2)
svystd(d$victim, d$w, d$age, d$sex, std, d$region, d$block, per = 1000)
#> svystd: standardised over 3 levels (taylor)
#>  grp      est       se       lo       hi       cv   n df
#>    f 187.5642 25.43232 136.0792 239.0492 13.55926 190 38
#>    m 202.8335 29.58877 142.9341 262.7328 14.58772 210 38
#>  grp     diff       se        lo       hi      stat         p    ratio       rlo
#>    m 15.26928 41.70492 -69.15792 99.69648 0.3661265 0.7163012 1.081408 0.7026236
#>       rhi
#>  1.664396
try(svystd(d$victim, d$w, d$age, d$sex, std[1:2], d$region, d$block))
#> Error : svystd: `std` and the levels of `strat` do not match: 65+.
```

### Panel attrition: response model, weights and worst-case bounds

[`panatt()`](https://rootcoder007.github.io/crimlab/reference/panatt.md):
For a panel in person-period form: the response rate of each period, a
model of response on baseline covariates (logistic, or weighting
classes), the inverse-probability weights that restore the baseline
sample among those who remain, their spread, the balance of the
covariates before and after weighting, and, for an outcome, its weighted
mean beside the bounds that hold whatever the reasons for attrition. It
uses baseline covariates only (none that change over time), gives no
standard error for the weighted mean, and no bounds under partial
assumptions on the attrition.

``` r

set.seed(1)
n <- 300
p <- data.frame(id = rep(1:n, 3), wave = rep(1:3, each = n),
                age = rep(round(runif(n, 16, 60)), 3),
                sex = rep(sample(c("f", "m"), n, TRUE), 3))
p$arrest <- rbinom(3 * n, 1, 0.3 - 0.003 * (p$age - 16))
# the young leave more often, and stay out
gone <- rbinom(n, 1, plogis(-1.5 - 0.04 * (p$age[1:n] - 38)))
gone3 <- pmax(gone, rbinom(n, 1, 0.15))
p$arrest[p$wave == 2 & gone == 1] <- NA
p$arrest[p$wave == 3 & gone3 == 1] <- NA
r <- panatt(p, "id", "wave", x = c("age", "sex"), y = "arrest")
r$per
#>   time elig resp      rate       cum     effn     deff       cv  ny       raw       est
#> 1    1  300  300 1.0000000 1.0000000 300.0000 1.000000 0.000000 300 0.2433333 0.2433333
#> 2    2  300  233 0.7766667 0.7766667 230.7137 1.009910 9.954685 233 0.2103004 0.2115962
#> 3    3  233  200 0.8583691 0.6666667 198.4011 1.008059 8.977250 200 0.2050000 0.2046960
#>          lo        hi        blo       bhi
#> 1 0.2433333 0.2433333 0.19469647 0.2919702
#> 2 0.1633333 0.3866667 0.12143216 0.4418654
#> 3 0.1366667 0.4700000 0.09773231 0.5265717
r$bal
#>   time term     base        raw        adj        smd0          smd1
#> 1    2  age 37.55333 38.6523605 37.5335950  0.09105999 -0.0016354204
#> 2    2 sexm  0.46000  0.4463519  0.4596286 -0.02738391 -0.0007451192
#> 3    3  age 37.55333 38.4200000 37.4933438  0.07180774 -0.0049704360
#> 4    3 sexm  0.46000  0.4400000  0.4611841 -0.04012862  0.0023757565
try(panatt(p, "id", "wave"))
#> Error : panatt: give `resp`, the response column, or `y`, whose missing values mark no response.
```

### Probability-proportional-to-size, balanced and spread samples

[`ppssmp()`](https://rootcoder007.github.io/crimlab/reference/ppssmp.md):
Draws a sample of fixed size `n` without replacement from a frame of N
units (addresses, street segments, grid cells, police beats) with
inclusion probabilities proportional to a measure of size, from a seed,
so that the same seed gives the same rows in R and on the command line.
`"sys"` is systematic sampling in frame order, `"pivot"` the ordered
pivotal method, `"lpm"` the local pivotal method, which spreads the
sample over the space of `x` (coordinates), and `"cube"` the cube
method, which balances the sample on the totals of the columns of `x`.
The weights 1 / pi_k go to
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
or
[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md).

``` r

set.seed(1)
fr <- data.frame(e = runif(200), n = runif(200), calls = rpois(200, 20) + 1)
s <- ppssmp(fr$calls, 20, seed = 3)
head(s$draw)
#>   row        pik         w
#> 1   2 0.13641900  7.330357
#> 2  11 0.10718636  9.329545
#> 3  23 0.09257004 10.802632
#> 4  33 0.11693057  8.552083
#> 5  43 0.09744214 10.262500
#> 6  53 0.11693057  8.552083
# spread over the map, and balanced on the calls and the coordinates
ppssmp(fr$calls, 20, "lpm", x = fr[, c("e", "n")], seed = 3)$bal
#>   var      tot       ht         rel
#> 1 pik  20.0000  20.0000  0.00000000
#> 2   e 103.5319 100.0341 -0.03378460
#> 3   n  93.8032 100.5468  0.07189136
ppssmp(fr$calls, 20, "cube", x = fr[, c("calls", "e")], seed = 3)$bal
#>     var       tot         ht         rel
#> 1   pik   20.0000   20.00000  0.00000000
#> 2 calls 4105.0000 4105.00000  0.00000000
#> 3     e  103.5319   93.81147 -0.09388817
try(ppssmp(fr$calls, 20, "lpm", seed = 3))
#> Error : ppssmp: `x` is needed for method "lpm".
```

``` r

plot(s)
```

![](surveys-and-summaries_files/figure-html/ppssmp-plot-1.png)

### Ratio and regression estimators, one- and two-phase

[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md):
Estimates the total and the mean of a survey variable `y` with the help
of an auxiliary variable `x` whose population total `tx` is known (the
recorded offences of every division, the calls of every beat, last
year’s census count): the ratio estimator, which scales the estimated
ratio B = ty / tx by `tx`, and the regression estimator, which corrects
the estimated total along the fitted line. With `x1`, the auxiliary
total is itself estimated from a larger first-phase simple random sample
(two-phase, or double, sampling). Standard errors are by linearisation
in the design of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md):
strata, first-stage units, weights and finite population corrections.

``` r

# Lohr Example 4.9: photo (x) and field (y) counts on 25 of 100 plots
x <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10,
       9, 6, 11, 7, 9, 11, 10, 10)
y <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12,
       9, 12, 13, 11, 10, 9, 8)
r <- svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
            type = "reg", N = 100)
r$est
#>     par          est         se          lo           hi
#> 1 slope    0.6132743  0.1259284    0.353371    0.8731777
#> 2 total 1198.9292035 40.7983114 1114.725627 1283.1327797
#> 3  mean   11.9892920  0.4079831   11.147256   12.8313278
svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), N = 100)$est
#>     par         est          se           lo          hi
#> 1 ratio    1.090566  0.04532288    0.9970242    1.184108
#> 2 total 1232.339623 51.21485411 1126.6373589 1338.041886
#> 3  mean   12.323396  0.51214854   11.2663736   13.380419
# two-phase: x on 60 plots, y on 25 of them
set.seed(1)
x1 <- c(x, rpois(35, 11))
svyrat(y, x, x1 = x1, N = 100)$est
#>     par         est         se         lo         hi
#> 1 ratio    1.090566         NA         NA         NA
#> 2 total 1226.886792 49.0015943 1125.75247 1328.02111
#> 3  mean   12.268868  0.4900159   11.25752   13.28021
op <- par(no.readonly = TRUE)
plot(r)
```

![](surveys-and-summaries_files/figure-html/svyrat-1.png)

``` r

par(op)
```

``` r

plot(r)
```

![](surveys-and-summaries_files/figure-html/svyrat-plot-1.png)

### Print and plot a ratio or regression estimate

[`?svyratmth`](https://rootcoder007.github.io/crimlab/reference/svyratmth.md):
[`print()`](https://rdrr.io/r/base/print.html) writes the kind of
estimator, the respondents and the degrees of freedom, then the table of
estimates of a
[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md)
result. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
the sample (`y` against the auxiliary `x`), the fitted line (through the
origin for the ratio estimator, the least-squares line for the
regression estimator), the sample means (a plus sign) and, when the
population mean of `x` is known, a dashed line at it and the estimate on
the line (a cross).

``` r

x <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10,
       9, 6, 11, 7, 9, 11, 10, 10)
y <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12,
       9, 12, 13, 11, 10, 9, 8)
r <- svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
            type = "reg", N = 100)
print(r)
#> svyrat: regression estimator, 25 respondents, 24 df
#>    par          est         se          lo           hi
#>  slope    0.6132743  0.1259284    0.353371    0.8731777
#>  total 1198.9292035 40.7983114 1114.725627 1283.1327797
#>   mean   11.9892920  0.4079831   11.147256   12.8313278
plot(r)
```

![](surveys-and-summaries_files/figure-html/svyratmth-1.png)

``` r

plot(r)
```

![](surveys-and-summaries_files/figure-html/svyratmth-plot-1.png)

## Summary statistics

### Mean, variance and correlation (C backend)

[`cmn()`](https://rootcoder007.github.io/crimlab/reference/cstat.md),
[`cvari()`](https://rootcoder007.github.io/crimlab/reference/cstat.md),
[`ccorr()`](https://rootcoder007.github.io/crimlab/reference/cstat.md):
[`cmn()`](https://rootcoder007.github.io/crimlab/reference/cstat.md),
[`cvari()`](https://rootcoder007.github.io/crimlab/reference/cstat.md)
and
[`ccorr()`](https://rootcoder007.github.io/crimlab/reference/cstat.md)
compute the mean, the sample variance and the Pearson correlation in
compiled code, the same kernels that crimlab’s other front ends (the
command line, Python and the bindings) call, so a result computed here
is the result they give. For everyday work
[`mean()`](https://rdrr.io/r/base/mean.html),
[`var()`](https://rdrr.io/r/stats/cor.html) and
[`cor()`](https://rdrr.io/r/stats/cor.html) give the same numbers.

``` r

cmn(1:10)
#> [1] 5.5
cmn(c(1, 2, NA))
#> [1] NA
cmn(c(1e308, 1e308))
#> [1] 1e+308
cvari(c(2, 4, 4, 4, 5, 5, 7, 9))
#> [1] 4.571429
all.equal(cvari(1:10), stats::var(1:10))
#> [1] TRUE
ccorr(1:10, (1:10)^2)
#> [1] 0.9745586
ccorr(1:10, 10:1)
#> [1] -1
try(cmn(c("1", "2")))
#> Error : cmn: `x` must be numbers (or TRUE and FALSE).
try(ccorr(1:3, 1:4))
#> Error : ccorr: `x` and `y` must have the same length.
```

### Standard deviation and Euclidean distance (C backend)

[`csdev()`](https://rootcoder007.github.io/crimlab/reference/cspread.md),
[`cdistm()`](https://rootcoder007.github.io/crimlab/reference/cspread.md):
[`csdev()`](https://rootcoder007.github.io/crimlab/reference/cspread.md)
returns the standard deviation of a numeric vector and
[`cdistm()`](https://rootcoder007.github.io/crimlab/reference/cspread.md)
the straight-line (Euclidean) distance between two vectors of the same
length.

``` r

csdev(c(2, 4, 4, 4, 5, 5, 7, 9))
#> [1] 2.13809
all.equal(csdev(1:10), stats::sd(1:10))
#> [1] TRUE
csdev(1:10, ddof = 0)
#> [1] 2.872281
csdev(c(3, NA, 5))
#> [1] NA
cdistm(c(0, 0), c(3, 4))
#> [1] 5
try(cdistm(1:3, 1:2))
#> Error : cdistm: `a` and `b` must have the same length.
```

### Normal density and log-density (C backend)

[`cnormpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md),
[`cnormlpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md):
[`cnormpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md)
evaluates the density of the normal distribution with a given mean and
standard deviation at each value of `x`;
[`cnormlpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md)
its logarithm, computed directly from the formula rather than as
`log(dnorm(x))`. Summing log-densities is how a normal model is scored,
and computing them directly keeps the sum finite far into the tails,
where the density itself underflows to zero.

``` r

cnormpdf(c(-1, 0, 1))
#> [1] 0.2419707 0.3989423 0.2419707
cnormpdf(c(0, 5, 10), mean = 5, sd = 2)
#> [1] 0.00876415 0.19947114 0.00876415
all.equal(cnormpdf(-2:2), stats::dnorm(-2:2))
#> [1] TRUE
stats::dnorm(50)
#> [1] 0
cnormlpdf(50)
#> [1] -1250.919
y <- c(4.8, 5.1, 5.6, 4.9, 5.3)
sum(cnormlpdf(y, mean = mean(y), sd = stats::sd(y)))
#> [1] -0.9121269
try(cnormpdf(0, sd = 0))
#> Error : cnormpdf: `sd` must be one positive finite number.
try(cnormlpdf(1, mean = c(0, 1)))
#> Error : cnormlpdf: `mean` must be one finite number.
```

### Mean, variance, skewness and kurtosis (C backend)

[`cmom()`](https://rootcoder007.github.io/crimlab/reference/cmom.md):
The four standard descriptive moments of a numeric vector in one call:
where it is centred, how spread out it is, whether it leans to one side
and how heavy its tails are.

``` r

cmom(c(2, 4, 4, 4, 5, 5, 7, 9))
#>      mean  variance  skewness  kurtosis 
#>  5.000000  4.571429  0.656250 -0.218750
m <- cmom(1:10)
all.equal(m[["variance"]], stats::var(1:10))
#> [1] TRUE
cmom(c(-2, -1, 0, 1, 2))[["skewness"]]
#> [1] 0
cmom(c(1, 2))
#>     mean variance skewness kurtosis 
#>      1.5      0.5      NaN      NaN
```

### Quantiles, median and robust spread (C backend)

[`cqnt()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
[`cmed()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
[`cmad()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
[`ciqr()`](https://rootcoder007.github.io/crimlab/reference/crob.md) and
others:
[`cqnt()`](https://rootcoder007.github.io/crimlab/reference/crob.md) is
the type-7 quantile, R’s default, so it agrees with
`stats::quantile(x, probs)`.
[`cmed()`](https://rootcoder007.github.io/crimlab/reference/crob.md) is
the 50% point.
[`cmad()`](https://rootcoder007.github.io/crimlab/reference/crob.md) is
the median absolute deviation scaled by `const` so that it estimates the
standard deviation of a normal sample.
[`ciqr()`](https://rootcoder007.github.io/crimlab/reference/crob.md) is
the interquartile range and
[`ctkyfnc()`](https://rootcoder007.github.io/crimlab/reference/crob.md)
the outlier fences drawn `k` IQRs beyond the quartiles. A single
corrupted row can move a mean or a variance arbitrarily far, but moves a
median or a MAD hardly at all, which is what is wanted when screening a
column of a released table for values to inspect by hand.

``` r

x <- c(2, 4, 4, 4, 5, 5, 7, 9)
cqnt(x, c(0.25, 0.5, 0.75))
#> 25% 50% 75% 
#> 4.0 4.5 5.5
cmed(x)
#> [1] 4.5
cmad(x)
#> [1] 0.7413
all.equal(cmad(x), stats::mad(x))
#> [1] TRUE
ciqr(x)
#> [1] 1.5
ctkyfnc(x)
#> lower upper 
#>  1.75  7.75
wild <- c(x, 1000)
f <- ctkyfnc(wild)
wild[wild < f[["lower"]] | wild > f[["upper"]]]
#> [1] 1000
cmed(c(1, NA, 3))
#> [1] NaN
try(cqnt(x, 1.5))
#> Error : cqnt: `probs` must lie in [0, 1].
```

### Trimmed and winsorized means (C backend)

[`ctrmmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md),
[`cwinsmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md):
Two ways to stop a handful of extreme rows dominating a column’s centre.
[`ctrmmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md)
drops the `floor(n * trim)` largest and smallest values, as
`mean(x, trim = )` does.
[`cwinsmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md)
instead sets them to the most extreme remaining values, so every
observation still counts; it is usually the better choice when the
extremes are real measurements and not errors.

``` r

x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 100)
mean(x)
#> [1] 14.5
ctrmmean(x, 0.1)
#> [1] 5.5
cwinsmean(x, 0.1)
#> [1] 5.5
all.equal(ctrmmean(x, 0.2), mean(x, trim = 0.2))
#> [1] TRUE
all.equal(ctrmmean(x, 0.5), cmed(x))
#> [1] TRUE
try(cwinsmean(x, 0.7))
#> Error : cwinsmean: `trim` must be one number from 0 to 0.5.
```

### Weighted mean and variance (C backend)

[`cwtd()`](https://rootcoder007.github.io/crimlab/reference/cwtd.md):
The weighted mean and variance of a numeric vector, for data where some
observations count for more than others: an average over areas weighted
by population, or measurements weighted by their precision.

``` r

x <- c(10, 20, 30, 40)
w <- c(1, 1, 2, 4)
cwtd(x, w)
#>     mean variance 
#>  31.2500 169.0476
all.equal(cwtd(x, w)[["mean"]], stats::weighted.mean(x, w))
#> [1] TRUE
all.equal(cwtd(x, rep(1, 4))[["variance"]], stats::var(x))
#> [1] TRUE
try(cwtd(x, c(1, -1, 1, 1)))
#> Error : cwtd: `w` must be non-negative and finite, not all zero.
```

### Rank correlation and midranks (C backend)

[`cspr()`](https://rootcoder007.github.io/crimlab/reference/crank.md),
[`cmidrk()`](https://rootcoder007.github.io/crimlab/reference/crank.md):
[`cspr()`](https://rootcoder007.github.io/crimlab/reference/crank.md) is
Spearman’s rho, the Pearson correlation of the ranks: it measures
monotone association and is unaffected by any order-preserving
transformation of either variable.
[`cmidrk()`](https://rootcoder007.github.io/crimlab/reference/crank.md)
gives the ranks themselves; tied values share the average of the ranks
they span, which is what makes the result agree with
[`stats::cor()`](https://rdrr.io/r/stats/cor.html) on tied data.

``` r

x <- c(1, 2, 3, 4, 5)
y <- c(2, 4, 9, 16, 25)
cspr(x, y)
#> [1] 1
ccorr(x, y)
#> [1] 0.9737247
xt <- c(1, 2, 2, 2, 5, 5, 7)
yt <- c(3, 1, 1, 4, 4, 9, 2)
all.equal(cspr(xt, yt), stats::cor(xt, yt, method = "spearman"))
#> [1] TRUE
cmidrk(xt)
#> [1] 1.0 3.0 3.0 3.0 5.5 5.5 7.0
cmidrk(c(3, NA, 1, 3))
#> [1] 2.5  NA 1.0 2.5
try(cspr(1:3, 1:4))
#> Error : cspr: `x` and `y` must have the same length.
```

### Covariance matrix (C backend)

[`ccovm()`](https://rootcoder007.github.io/crimlab/reference/ccovm.md):
The covariance of every pair of columns of a numeric matrix or data
frame. Column names are carried to both dimensions of the result.

``` r

X <- cbind(a = c(1, 2, 3, 4), b = c(2, 4, 7, 8), c = c(5, 3, 2, 1))
ccovm(X)
#>           a         b         c
#> a  1.666667  3.500000 -2.166667
#> b  3.500000  7.583333 -4.583333
#> c -2.166667 -4.583333  2.916667
all.equal(ccovm(X), stats::cov(X))
#> [1] TRUE
ccovm(data.frame(u = 1:5, v = c(2, 1, 4, 3, 6)))
#>     u   v
#> u 2.5 2.5
#> v 2.5 3.7
try(ccovm(1:5))
#> Error : ccovm: `x` must be a numeric matrix or data frame.
```

### Bootstrap replicate means (C backend)

[`cbootmean()`](https://rootcoder007.github.io/crimlab/reference/cbootmean.md):
`B` resamples of `x`, drawn with replacement and each the length of `x`,
with the mean of each. The spread of these replicate means estimates the
standard error of the sample mean, and their quantiles give a percentile
interval, without assuming the data are normal (Efron and Tibshirani,
1993). The draws come from the core’s own 64-bit Mersenne Twister seeded
by `seed`, not from R’s generator, so a seed gives the same replicates
in every front end and on every platform, and R’s random stream is left
untouched.

``` r

set.seed(1)
x <- stats::rnorm(50, mean = 5)
reps <- cbootmean(x, B = 500, seed = 7)
c(sample = mean(x), bootstrap = mean(reps))
#>    sample bootstrap 
#>  5.100448  5.097066
stats::quantile(reps, c(0.025, 0.975))
#>     2.5%    97.5% 
#> 4.864298 5.311439
identical(cbootmean(x, 10, seed = 1), cbootmean(x, 100, seed = 1)[1:10])
#> [1] TRUE
try(cbootmean(x, B = 0))
#> Error : cbootmean: `B` must be one whole number from 1.
```

### Trimmed inverse-probability weights (C backend)

[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md):
The inverse-probability-of-treatment weights 1/e for the treated and
1/(1-e) for the untreated, with the propensity score clamped into
\[trimlo, trimhi\] first: an untrimmed score near 0 or 1 gives one
observation a weight large enough to dominate the estimate. The weights
reweight a treated and an untreated group so that each resembles the
whole sample on the covariates behind the propensity score (Rosenbaum
and Rubin, 1983).

``` r

cipw(c(1, 0, 1, 0), c(0.5, 0.25, 0.02, 0.9))
#> [1]  2.000000  1.333333 50.000000 10.000000
cipw(c(1, 0, 1, 0), c(0.5, 0.25, 0.02, 0.9), trimlo = 0.1)
#> [1]  2.000000  1.333333 10.000000 10.000000
cipw(c(TRUE, FALSE), c(0.4, 0.4))
#> [1] 2.500000 1.666667
try(cipw(c(1, 2), c(0.5, 0.5)))
#> Error : cipw: `treat` must be coded 0/1.
```

### Regularized incomplete gamma function (C backend)

[`cgamcdf()`](https://rootcoder007.github.io/crimlab/reference/cgamcdf.md):
The lower regularized incomplete gamma function P(a, x), the
distribution function of a gamma distribution with shape `a` and unit
rate; the p-value of a chi-square statistic q on k degrees of freedom is
1 - P(k/2, q/2).

``` r

cgamcdf(3.5, c(0.5, 1, 4, 12))
#> [1] 0.005171463 0.040159631 0.667406097 0.998860649
all.equal(cgamcdf(3.5, c(0.5, 1, 4, 12)),
          stats::pgamma(c(0.5, 1, 4, 12), shape = 3.5))
#> [1] TRUE
1 - cgamcdf(2 / 2, 5.99 / 2)
#> [1] 0.05003663
try(cgamcdf(0, 1))
#> Error : cgamcdf: `shape` must be one positive number.
```

### Reproducible uniforms (splitmix64)

[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md):
Returns `n` pseudo-random numbers on \[0, 1) from a 64-bit seed with the
splitmix64 generator. The stream depends only on `seed`, and any program
that implements splitmix64 (Python, Go, a spreadsheet macro) computes
the same numbers, so a subsample or a jitter drawn in one language can
be reproduced exactly in another.

``` r

cunif(3, 42)
#> [1] 0.7415649 0.1599104 0.2786011
all.equal(cunif(3, 7), cunif(10, 7)[1:3])
#> [1] TRUE
set.seed(1)
a <- runif(1)
set.seed(1)
invisible(cunif(100, 9))
b <- runif(1)
identical(a, b)
#> [1] TRUE
try(cunif(-1, 1))
#> Error : cunif: `n` must be one whole number from 0.
try(cunif(2, 2^53))
#> Error : cunif: `seed` must be one whole number from 0, below 2^53.
```
