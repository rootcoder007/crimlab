# Courts, sentencing and the life course

Judge-leniency designs, sentencing models, the age-crime curve,
cumulative risk and the justice pipeline.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Courts and sentencing

### The judge-leniency instrument

[`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md):
When cases are assigned to judges at random, the judge’s leniency is an
instrument for the decision (detention, a custodial sentence): the
difference in outcomes between lenient and strict judges over the
difference in decisions is the Wald ratio (Imbens and Angrist 1994). It
is the average effect on the compliers, the cases whose decision depends
on the judge, only if no case defies (is detained by the lenient judge
and released by the strict one). With a share of defiers `s` whose
effect is `e`, the compliers number the first stage plus `s` and their
effect is `(wald * fs + s * e) / (fs + s)`; `sens` gives it over a grid,
so a reader sees how far the conclusion rests on monotonicity (de
Chaisemartin 2017). Code `z` so that the first stage is positive (1 for
the judge whose decision is more often 1); `ceff` is `NA` wherever the
complier share `fs + s` is not above 0.

``` r

set.seed(7)
z <- rbinom(1000, 1, 0.5)
d <- rbinom(1000, 1, ifelse(z == 1, 0.5, 0.3))
y <- rbinom(1000, 1, 0.2 + 0.1 * d)
jdgiv(z, d, y)
#> jdgiv: observed 
#>         fs        itt       wald 
#> 0.17540926 0.03159655 0.18013046 
#>  complier    always     never 
#> 0.1754093 0.3043478 0.5202429 
#>   dsh deff    cshare      ceff
#>  0.00    0 0.1754093 0.1801305
#>  0.05    0 0.2254093 0.1401741
#>  0.10    0 0.2754093 0.1147258
```

``` r

res <- jdgiv(z, d, y)
plot(res)
```

![](courts-and-life-course_files/figure-html/jdgiv-plot-1.png)

### Do judges’ leniency rankings hold? Monotonicity checks

[`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md):
The decision rate of each judge (with a chi-square test that the rate is
the same for all, and its range), and two checks of the monotonicity a
judge-leniency design rests on.

``` r

set.seed(9)
j <- sample(paste0("J", 1:6), 1200, TRUE)
len <- c(J1 = 0.2, J2 = 0.3, J3 = 0.35, J4 = 0.4, J5 = 0.5, J6 = 0.6)
d <- rbinom(1200, 1, len[j])
g <- sample(c("adult", "youth"), 1200, TRUE)
r <- jmono(j, d, grp = g)
r$sub$summary
#>       pairs    reversed       share      signif     refuted      judges 
#> 30.00000000  1.00000000  0.03333333  0.00000000  0.00000000  0.00000000
```

``` r

plot(r)
```

![](courts-and-life-course_files/figure-html/jmono-plot-1.png)

### Sentences at, below and above a mandatory minimum

[`mmshr()`](https://rootcoder007.github.io/crimlab/reference/mmshr.md):
The shares of sentences at the mandatory minimum, below it (where a
court found a way around it) and above it, and the mean excess of those
above, overall and by group (offence, court).

``` r

mmshr(c(365, 400, 300, 365, 730), 365, c("a", "a", "b", "b", "b"))
#> mmshr: sentences against the minimum
#>  group n        at     below     above mexcess
#>      a 2 0.5000000 0.0000000 0.5000000      35
#>      b 3 0.3333333 0.3333333 0.3333333     365
#>    all 5 0.4000000 0.2000000 0.4000000     200
```

``` r

res <- mmshr(c(365, 400, 300, 365, 730), 365, c("a", "a", "b", "b", "b"))
plot(res)
```

![](courts-and-life-course_files/figure-html/mmshr-plot-1.png)

### Credit for pre-sentence custody

[`pscred()`](https://rootcoder007.github.io/crimlab/reference/pscred.md):
The credit a Canadian court gives for time held in custody before
sentence: each day held counts for at most one day of the sentence
(Criminal Code s. 719(3)) or, where the circumstances justify it, for at
most one and a half days (s. 719(3.1)). With the sentence imposed, the
time left to serve after the credit is given too.

``` r

pscred(c(10, 30, 45))
#>   days ratio credit
#> 1   10   1.5   15.0
#> 2   30   1.5   45.0
#> 3   45   1.5   67.5
pscred(c(10, 30, 45), ratio = c(1, 1.5, 1.5), sentence = 60)
#>   days ratio credit sentence remain
#> 1   10   1.0   10.0       60     50
#> 2   30   1.5   45.0       60     15
#> 3   45   1.5   67.5       60      0
```

### The generalised ordered logit

[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md):
An ordered outcome (a risk level, a charge’s seriousness, a sentence
band) regressed on covariates without forcing each covariate to act the
same way at every cut of the scale. For an outcome with levels 1, …, M,
each threshold `j < M` has its own intercept and slopes, P(y \> j) =
F(a_j + x b_j) with `F` the logistic distribution function (Peterson and
Harrell 1990; Williams 2006, the parameterisation of ‘gologit2’); a
covariate named in `par` keeps one slope for all the thresholds, as in
the proportional-odds model, so that `par = x` is that model. O’Connell
and Laniyonu (2025) fit Bayesian ordinal models whose effects vary by
threshold to the low, medium and high risk scores of people in Canadian
federal prisons, and find the disadvantage of Black and Indigenous men
in the offender security level larger at the low-to-medium threshold
than at the medium-to-high one; a proportional-odds model would give a
single effect for both.
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
fits these models by maximum likelihood (the cumulative one, or with
`fam = "acat"` the adjacent-category one), not their Bayesian model, so
its estimates are not expected to match theirs.

``` r

set.seed(7)
n <- 400
d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
e1 <- 0.5 + 0.8 * d$race - 0.5 * d$age
e2 <- -1 + 0.1 * d$race - 0.5 * d$age
u <- runif(n)
d$risk <- factor(1 + (u < plogis(e1)) + (u < plogis(e2)), 1:3,
                 c("low", "med", "high"))
r <- gologt(d, "risk", c("race", "age"), par = "age")
r
#> gologt: generalised ordered logit, 400 rows, 3 levels; log-likelihood -414.564
#>         term      thr        est         se          z            p         lo
#>  (Intercept)  low|med  0.5549532 0.14198273  3.9085966 9.283381e-05  0.2766722
#>  (Intercept) med|high -0.8280251 0.14776492 -5.6036652 2.098659e-08 -1.1176390
#>         race  low|med  0.5972905 0.22943154  2.6033496 9.231777e-03  0.1476129
#>         race med|high -0.1312269 0.22560745 -0.5816604 5.607954e-01 -0.5734094
#>          age      all -0.5709891 0.09757872 -5.8515741 4.869423e-09 -0.7622399
#>          hi
#>   0.8332342
#>  -0.5384112
#>   1.0469681
#>   0.3109556
#>  -0.3797383
#> against proportional odds: LR 8.875 on 1 df, p 0.00289
# the adjacent-category logit
gologt(d, "risk", c("race", "age"), par = "age", fam = "acat")
#> gologt: adjacent-category logit, 400 rows, 3 levels; log-likelihood -414.947
#>         term      thr         est         se          z            p         lo
#>  (Intercept)  low|med -0.12942239 0.16488748 -0.7849134 4.325043e-01 -0.4525959
#>  (Intercept) med|high -0.06542322 0.17244880 -0.3793777 7.044074e-01 -0.4034167
#>         race  low|med  0.80885941 0.25234561  3.2053634 1.348920e-03  0.3142711
#>         race med|high -0.43667195 0.24866643 -1.7560551 7.907900e-02 -0.9240492
#>          age      all -0.39311020 0.07020423 -5.5995228 2.149426e-08 -0.5307080
#>          hi
#>   0.1937511
#>   0.2725702
#>   1.3034477
#>   0.0507053
#>  -0.2555124
#> against parallel slopes: LR 8.857 on 1 df, p 0.00292
try(gologt(d, "risk", "race", fam = "probit"))
#> Error : gologt: `fam` must be one of "cum", "acat", not "probit".
```

### The slopes of a generalised ordered logit by threshold

[`gocoef()`](https://rootcoder007.github.io/crimlab/reference/gocoef.md):
The coefficients of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
laid out as a table: one row per threshold of the outcome, one column
per term, so that a covariate’s slopes can be read across the cuts of
the scale (a parallel covariate repeats its one slope), with their
standard errors and, for the free covariates, the Wald test that the
slopes are equal. For a fit with `fam = "acat"` the rows are the pairs
of neighbouring levels and the slopes the log odds ratios of each level
against the one below.

``` r

set.seed(8)
n <- 300
d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
u <- runif(n)
d$risk <- 1 + (u < plogis(0.5 + 0.8 * d$race)) +
  (u < plogis(-1 + 0.1 * d$race - 0.3 * d$age))
gocoef(gologt(d, "risk", c("race", "age")), "race")
#> $est
#>            race
#> 1|2  0.69848026
#> 2|3 -0.03629893
#> 
#> $se
#>          race
#> 1|2 0.2765599
#> 2|3 0.2509516
#> 
#> $wald
#>   term     stat df          p
#> 1 race 6.354064  1 0.01171127
```

### Disparity between decision-makers assigned cases as if at random

[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md):
How much judges (or officers, adjudicators) differ in the rate of a
yes-or-no decision (detention, a custodial sentence, a search) when the
cases reach them as if at random within cells of court and period: each
one’s rate with an interval, the test that all decide alike, the spread
of their effects net of the noise of their caseloads, shrunken rates,
and, by a group of defendants, whether the gap between groups differs
from one judge to the next.

``` r

set.seed(8)
n <- 1500
cell <- sample(sprintf("court%d-q%d", rep(1:3, 4), rep(1:4, each = 3)),
               n, TRUE)
judge <- paste0(substr(cell, 1, 6), "-j", sample(1:3, n, TRUE))
race <- sample(c("black", "white"), n, TRUE)
len <- 0.3 + 0.05 * (substr(judge, 9, 9) == "1")
d <- rbinom(n, 1, len + 0.04 * (race == "black"))
r <- jdgdsp(judge, d, strata = cell, grp = race, nperm = 199, seed = 1)
r$test
#>          q df           p pperm nperm
#> 1 16.86719  6 0.009783922 0.015   199
r$spread
#>         tau2      sdnet      sdraw     range   rangeshr
#> 1 0.00115933 0.03404893 0.04982563 0.1481154 0.06953751
head(r$judges)
#>       judge   n  d      rate        lo        hi       exp         eff         se
#> 1 court1-j1 169 67 0.3964497 0.3257901 0.4717122 0.3279841  0.06846563 0.03596742
#> 2 court1-j2 167 44 0.2634731 0.2025215 0.3350615 0.3266223 -0.06314922 0.03615929
#> 3 court1-j3 185 58 0.3135135 0.2510311 0.3835830 0.3190528 -0.00553931 0.03414363
#> 4 court2-j1 164 66 0.4024390 0.3304493 0.4788946 0.3174728  0.08496623 0.03622093
#> 5 court2-j2 157 43 0.2738854 0.2101560 0.3484156 0.3239545 -0.05006912 0.03719829
#> 6 court2-j3 158 45 0.2848101 0.2201974 0.3596383 0.3232507 -0.03844057 0.03706308
#>           b       shr
#> 1 0.5273800 0.3603423
#> 2 0.5300314 0.2969441
#> 3 0.5013887 0.3162909
#> 4 0.5308799 0.3573322
#> 5 0.5441170 0.3011288
#> 6 0.5423099 0.3056568
r$gaptest
#>          q df         p tau2      pooled
#> 1 3.091479  8 0.9284862    0 -0.03814897
try(jdgdsp(judge, d, grp = rep("a", n)))
#> Error : jdgdsp: `grp` must hold exactly two groups.
```

### The adjacent-category logit model

[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md):
The adjacent-category logit model

``` r

set.seed(5)
n <- 500
d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
e1 <- 0.4 + 0.7 * d$race - 0.3 * d$age
e2 <- -1 + 0.1 * d$race - 0.3 * d$age
u <- runif(n)
p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
p3 <- exp(e1 + e2) * p1
d$risk <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
                 c("low", "med", "high"))
r <- acatlg(d, "risk", c("race", "age"), par = "age")
r$coef
#>          term      thr        est         se          z            p         lo
#> 1 (Intercept)  low|med  0.4164731 0.13218051  3.1507910 1.628290e-03  0.1574041
#> 2 (Intercept) med|high -1.0318432 0.16215671 -6.3632469 1.975328e-10 -1.3496645
#> 3        race  low|med  0.6139754 0.22289212  2.7545857 5.876649e-03  0.1771149
#> 4        race med|high -0.0785512 0.24415816 -0.3217226 7.476629e-01 -0.5570924
#> 5         age      all -0.3356281 0.06832359 -4.9123307 9.000010e-07 -0.4695398
#>           hi
#> 1  0.6755422
#> 2 -0.7140219
#> 3  1.0508360
#> 4  0.3999900
#> 5 -0.2017163
r$wald
#>   term     stat df          p
#> 1 race 3.459921  1 0.06287333
#> 2  age       NA NA         NA
try(acatlg(d, "risk", "sex"))
#> Error : acatlg: `x` names columns not in `data`: sex.
```

### Predicted probabilities of an ordered outcome at profiles

[`goprob()`](https://rootcoder007.github.io/crimlab/reference/goprob.md):
After a fit of an ordered outcome (a risk level, a security
classification, a sentence band) or of a 0/1 outcome, the probability of
each level for chosen kinds of person, and how two of them compare: the
difference in percentage points and the ratio (“1.67 times as likely”).
O’Connell and Laniyonu (2025) report their models of risk scores this
way: the probability of a low, medium and high score for White, Black
and Indigenous men and women at the mean age, and ratios of those
probabilities between groups.

``` r

set.seed(3)
n <- 600
d <- data.frame(black = rbinom(n, 1, 0.3), female = rbinom(n, 1, 0.2),
                agec = rnorm(n))
e1 <- 0.6 + 0.5 * d$black - 0.8 * d$female
e2 <- -1.8 + 0.1 * d$black - 0.3 * d$female
u <- runif(n)
p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
p3 <- exp(e1 + e2) * p1
d$risk <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
                 c("low", "medium", "high"))
f <- acatlg(d, "risk", c("black", "female", "agec"), par = "agec")
at <- data.frame(black = c(0, 1, 0), female = c(0, 0, 1), agec = 0)
goprob(f, at)
#> $prob
#>   prof    lev          p         se         lo         hi
#> 1    1    low 0.30434134 0.02421223 0.25688624 0.35179645
#> 2    1 medium 0.59561270 0.02586431 0.54491959 0.64630581
#> 3    1   high 0.10004596 0.01603478 0.06861837 0.13147354
#> 4    2    low 0.18077956 0.02800334 0.12589402 0.23566510
#> 5    2 medium 0.65683262 0.03575508 0.58675395 0.72691128
#> 6    2   high 0.16238783 0.02915869 0.10523785 0.21953780
#> 7    3    low 0.48823325 0.05262617 0.38508785 0.59137864
#> 8    3 medium 0.48360701 0.05208619 0.38151994 0.58569407
#> 9    3   high 0.02815975 0.01451615 0.00000000 0.05661087
#> 
#> $diff
#>   prof ref    lev          d       se          lo         hi
#> 1    2   1    low -12.356179 3.469881 -19.1570205 -5.5553366
#> 2    2   1 medium   6.121992 4.209121  -2.1277348 14.3717181
#> 3    2   1   high   6.234187 3.274749  -0.1842024 12.6525762
#> 4    3   1    low  18.389190 5.453200   7.7011141 29.0772669
#> 5    3   1 medium -11.200570 5.459934 -21.9018441 -0.4992949
#> 6    3   1   high  -7.188621 1.975955 -11.0614222 -3.3158196
#> 
#> $ratio
#>   prof ref    lev         r         se        lo        hi
#> 1    2   1    low 0.5940026 0.09814455 0.4296828 0.8211619
#> 2    2   1 medium 1.1027848 0.07314867 0.9683443 1.2558903
#> 3    2   1   high 1.6231323 0.38334571 1.0216923 2.5786223
#> 4    3   1    low 1.6042291 0.19892938 1.2580989 2.0455873
#> 5    3   1 medium 0.8119488 0.08929274 0.6545143 1.0072520
#> 6    3   1   high 0.2814681 0.14460720 0.1028290 0.7704473
goprob(f, at, nsim = 500, seed = 1)$ratio
#>   prof ref    lev         r         se         lo        hi
#> 1    2   1    low 0.5940026 0.09927396 0.42005810 0.7994798
#> 2    2   1 medium 1.1027848 0.07024245 0.97178311 1.2442850
#> 3    2   1   high 1.6231323 0.36430515 1.06741379 2.4826735
#> 4    3   1    low 1.6042291 0.19687034 1.25449769 2.0405792
#> 5    3   1 medium 0.8119488 0.08845576 0.64236636 0.9746743
#> 6    3   1   high 0.2814681 0.15537192 0.09971035 0.6622577
try(goprob(f, data.frame(black = 1)))
#> Error : goprob: `at` has no column for female, agec.
```

### Bayesian ordinal regression with threshold-varying effects

[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md):
The ordered-outcome models of
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
(`fam = "acat"`, the default) and
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
(`fam = "cum"`), each slope free by threshold unless named in `par`,
fitted in a Bayesian way: the model O’Connell and Laniyonu (2025) fit to
the security levels and reintegration scores of people in Canadian
federal prison, with race and gender effects that differ at the
low-to-medium and the medium-to-high threshold. The two families are
those of Bürkner and Vuorre (2019), whose tutorial sets out when each
fits.

``` r

set.seed(4)
n <- 300
d <- data.frame(black = rbinom(n, 1, 0.4), agec = rnorm(n))
e1 <- 0.5 + 0.6 * d$black
e2 <- -1 + 0.1 * d$black
u <- runif(n)
p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
p3 <- exp(e1 + e2) * p1
d$osl <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
                c("low", "medium", "high"))
b <- bayord(d, "osl", c("black", "agec"), par = "agec", iter = 200,
            warm = 100, chains = 2, seed = 1, keep = TRUE)
b$coef
#>          term         thr        est         med         sd          lo         hi
#> 1 (Intercept)  low|medium  0.2173633  0.22228554 0.14685521 -0.07696957  0.4933875
#> 2 (Intercept) medium|high -1.4003570 -1.39776680 0.24417722 -1.86753694 -0.9575398
#> 3       black  low|medium  1.3696260  1.38604709 0.30920392  0.79838811  2.0252455
#> 4       black medium|high  0.2217335  0.21594898 0.32522481 -0.41564664  0.8546088
#> 5        agec         all  0.0694846  0.07274002 0.09376072 -0.11350957  0.2680719
#>        rhat      ess
#> 1 0.9969733 803.4976
#> 2 0.9980655 740.6767
#> 3 1.0012591 713.1900
#> 4 0.9999900 624.8823
#> 5 1.0207496 863.3747
goprob(b, data.frame(black = 0:1, agec = 0))$ratio
#>   prof ref    lev        r         se        lo        hi
#> 1    2   1    low 0.354413 0.08729305 0.2100871 0.5457271
#> 2    2   1 medium 1.358640 0.12940211 1.1387054 1.6309011
#> 3    2   1   high 1.751020 0.48361634 0.9814464 2.9489365
try(bayord(d, "osl", "black", psd = 0))
#> Error : bayord: `psd` must be one positive number, or Inf.
```

### Multinomial logit

[`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md):
An outcome with unordered categories (the result of a stop: warning,
citation, arrest; the release decision; the disposition; the type of
sentence) regressed on covariates by the baseline-category logit, fitted
by maximum likelihood: each category but the reference has its own
intercept and slopes, the log odds of that category against the
reference.
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
and
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
need an ordered outcome; here the order of the categories does not
matter, and changing the reference only re-expresses the same fit.
Reported are the coefficients with relative-risk ratios,
likelihood-ratio and Wald tests of each covariate, average marginal
effects on each category’s probability and predicted probabilities at
given profiles.

``` r

set.seed(4)
n <- 400
d <- data.frame(night = rbinom(n, 1, 0.4), age = rnorm(n))
e2 <- -0.3 + 0.8 * d$night - 0.4 * d$age
e3 <- -1 + 1.2 * d$night + 0.3 * d$age
u <- runif(n) * (1 + exp(e2) + exp(e3))
d$out <- c("warning", "citation", "arrest")[1 + (u > 1) +
                                              (u > 1 + exp(e2))]
r <- mnlogt(d, "out", c("night", "age"), ref = "warning",
            at = data.frame(night = 0:1, age = 0))
r
#> mnlogt: multinomial logit, 400 rows, 3 categories (reference warning); log-likelihood -394.028
#>       out        term     est     se       z         p    rrr     lo     hi
#>    arrest (Intercept) -0.9892 0.1926 -5.1372 2.789e-07 0.3719 0.2550 0.5424
#>    arrest       night  1.0843 0.2854  3.7996 1.449e-04 2.9575 1.6905 5.1742
#>    arrest         age  0.3476 0.1563  2.2237 2.617e-02 1.4157 1.0421 1.9233
#>  citation (Intercept) -0.1012 0.1476 -0.6857 4.929e-01 0.9037 0.6767 1.2070
#>  citation       night  0.5648 0.2505  2.2546 2.416e-02 1.7591 1.0766 2.8744
#>  citation         age -0.6313 0.1345 -4.6951 2.665e-06 0.5319 0.4087 0.6923
#> against intercepts only: LR 64.42 on 4 df, p 3.42e-13; McFadden R2 0.0756
r$ame
#>    term      lev         est         se          z            p          lo          hi
#> 1 night  warning -0.16439287 0.04654251 -3.5321011 4.122717e-04 -0.25561452 -0.07317121
#> 2 night   arrest  0.13202939 0.04218731  3.1295993 1.750449e-03  0.04934377  0.21471500
#> 3 night citation  0.03236348 0.04776530  0.6775522 4.980557e-01 -0.06125478  0.12598174
#> 4   age  warning  0.06064297 0.02331125  2.6014464 9.283158e-03  0.01495376  0.10633217
#> 5   age   arrest  0.10486647 0.02025067  5.1784190 2.237742e-07  0.06517588  0.14455706
#> 6   age citation -0.16550943 0.02194199 -7.5430451 4.591222e-14 -0.20851494 -0.12250392
r$prob
#>   prof      lev         p         se        lo        hi
#> 1    1  warning 0.4394427 0.03310305 0.3745619 0.5043235
#> 2    1   arrest 0.1634218 0.02478487 0.1148444 0.2119993
#> 3    1 citation 0.3971355 0.03326941 0.3319286 0.4623423
#> 4    2  warning 0.2710304 0.03679215 0.1989192 0.3431417
#> 5    2   arrest 0.2980913 0.03842764 0.2227745 0.3734081
#> 6    2 citation 0.4308783 0.04195935 0.3486395 0.5131171
try(mnlogt(d, "out", "night", ref = "release"))
#> Error : mnlogt: `ref` must be one of the categories: arrest, citation, warning.
```

### Logistic regression with a random intercept per group

[`mlvlgt()`](https://rootcoder007.github.io/crimlab/reference/mlvlgt.md):
A 0/1 outcome of decisions nested in decision makers or places (searches
in officers, detention in courts, prison in judges, force in police
services) regressed on covariates with a normal random intercept for
each group, by maximum likelihood with adaptive Gauss-Hermite
quadrature. Reported are the coefficients as odds ratios within a group,
the standard deviation of the intercepts with the intraclass correlation
and the median odds ratio, the likelihood-ratio test of no group
differences, the empirical-Bayes effect of each group (with a
caterpillar [`plot()`](https://rdrr.io/r/graphics/plot.default.html)),
and population-averaged probabilities at given profiles.
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
is the same model for counts;
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
describes the spread between decision makers without covariates.

``` r

set.seed(6)
g <- rep(1:20, each = 25)
d <- data.frame(night = rbinom(500, 1, 0.4))
y <- rbinom(500, 1, plogis(-0.5 + 0.8 * d$night + rnorm(20, 0, 0.7)[g]))
r <- mlvlgt(y, d, g, nq = 7, at = data.frame(night = 0:1))
r
#> mlvlgt: logistic regression with a random intercept per group
#> 500 rows in 20 groups; 7 quadrature nodes; log-likelihood -309.0216
#>         term     est     se      z        p     or     lo    hi
#>  (Intercept) -0.4710 0.2737 -1.721 0.085274 0.6244 0.3652 1.068
#>        night  0.6525 0.2089  3.123 0.001792 1.9203 1.2750 2.892
#> sigma 1.062 (0.7113 to 1.587); intraclass correlation 0.2555; median odds ratio 2.755
#> against sigma = 0: LR 61.29, p 2.47e-15 (half chi-square on 1 df)
r$prob
#>   prof      cond         p         se        lo        hi
#> 1    1 0.3843799 0.4055226 0.05373742 0.3001992 0.5108460
#> 2    2 0.5452506 0.5367369 0.05797580 0.4231064 0.6503674
head(r$re)
#>   grp  n        mode        mean        sd          lo         hi
#> 1   1 25 -0.27028247 -0.28137438 0.3897839 -1.04533685  0.4825881
#> 2   2 25 -1.69514074 -1.76483950 0.5211460 -2.78626679 -0.7434122
#> 3   3 25  0.35357349  0.35929335 0.3857309 -0.39672530  1.1153120
#> 4   4 25 -0.69637152 -0.73074243 0.4277102 -1.56903906  0.1075542
#> 5   5 25  0.69303024  0.70743191 0.3933466 -0.06351318  1.4783770
#> 6   6 25  0.06167219  0.05386192 0.3858413 -0.70237321  0.8100971
plot(r)
```

![](courts-and-life-course_files/figure-html/mlvlgt-1.png)

``` r

try(mlvlgt(y, d, rep(1, 500)))
#> Error : mlvlgt: `grp` needs two groups or more, one with two rows or more.
```

``` r

plot(r)
```

![](courts-and-life-course_files/figure-html/mlvlgt-plot-1.png)

### Quantile regression

[`qntreg()`](https://rootcoder007.github.io/crimlab/reference/qntreg.md):
The conditional quantiles of an outcome (sentence length, bail amount,
days to disposition, loss) as linear functions of covariates (Koenker
and Bassett 1978), for one or several quantiles, solved exactly as a
linear programme. Where least squares describes the mean, the
coefficients at tau = 0.5 describe the median and those at 0.9 the top
of the distribution, so that a disparity that differs between typical
and long sentences shows (Britt 2009). Reported are the coefficients at
each `tau` with standard errors by the bootstrap (rows or clusters) or
by the iid or sandwich formulas, Wald tests that the slopes are equal
across `tau`, the goodness of fit R1, and a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
coefficient against `tau`.

``` r

set.seed(8)
n <- 300
d <- data.frame(prior = rpois(n, 2), trial = rbinom(n, 1, 0.3))
# months: the penalty for a trial grows towards the top
mo <- 6 + 4 * d$prior + (2 + 10 * d$trial) * rexp(n)
r <- qntreg(mo, d, tau = c(0.25, 0.5, 0.9), nboot = 50, seed = 1)
r
#> qntreg: quantile regression, 300 rows; standard errors from 50 bootstrap samples
#>   tau        term    est      se      z          p     lo     hi
#>  0.25 (Intercept)  6.728 0.10956 61.404  0.000e+00  6.513  6.942
#>  0.25       prior  3.947 0.04441 88.876  0.000e+00  3.860  4.034
#>  0.25       trial  2.400 0.43713  5.489  4.033e-08  1.543  3.256
#>  0.50 (Intercept)  7.780 0.27804 27.981 2.781e-172  7.235  8.325
#>  0.50       prior  3.853 0.09205 41.862  0.000e+00  3.673  4.034
#>  0.50       trial  5.600 1.70680  3.281  1.033e-03  2.255  8.946
#>  0.90 (Intercept) 10.953 0.65729 16.664  2.404e-62  9.665 12.241
#>  0.90       prior  3.871 0.30910 12.523  5.613e-36  3.265  4.477
#>  0.90       trial 23.534 6.18321  3.806  1.411e-04 11.416 35.653
#> R1: 0.549 (tau 0.25), 0.486 (tau 0.50), 0.451 (tau 0.90)
#> equal slopes across tau: Wald 19.6 on 4 df, p 0.000599
#> note: tau 0.25, 0.5: the minimum may not be unique (a dual value at its bound); the vertex reported depends on the order of the rows
r$eq
#>    term      stat df            p
#> 1 prior  1.796906  2 0.4071991702
#> 2 trial 13.341137  2 0.0012676780
#> 3 (all) 19.598334  4 0.0005993302
plot(r, term = "trial")
```

![](courts-and-life-course_files/figure-html/qntreg-1.png)

``` r

qntreg(mo, d, tau = 0.5, se = "nid")$coef
#>   tau        term      est         se         z             p       lo       hi
#> 1 0.5 (Intercept) 7.779680 0.29916419 26.004716 4.379842e-149 7.193329 8.366031
#> 2 0.5       prior 3.853345 0.08537216 45.135845  0.000000e+00 3.686018 4.020671
#> 3 0.5       trial 5.172726 1.41774720  3.648553  2.637213e-04 2.393993 7.951459
try(qntreg(mo, d, tau = 1))
#> Error : qntreg: `tau` must be distinct numbers strictly between 0 and 1.
```

``` r

plot(r)
```

![](courts-and-life-course_files/figure-html/qntreg-plot-1.png)

### Balance of cases across leniency groups within cells

[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md):
Comparisons between lenient and strict decision-makers
([`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md))
assume that, within a cell (a court and a day, say), cases reach
decision-makers as if at random.
[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md)
checks this as Kleinberg et al. (2018, IV.B, Figure III) do: in each
cell it computes the one-way analysis-of-variance F statistic of an
index of baseline risk on the leniency groups, refers it to the
permutation distribution of the group labels within the cell, and
reports the cells’ p-values, their histogram and a Kolmogorov-Smirnov
statistic against the uniform distribution they have when assignment is
random.

``` r

set.seed(1)
n <- 600
cell <- sample(paste0("c", 1:12), n, TRUE)
len <- sample(1:3, n, TRUE)
r <- jdgbal(rnorm(n), len, cell, nperm = 199, seed = 3)
r$hist
#>  [1] 0 2 1 2 2 1 1 0 0 3
r$ks
#>          d          p          m 
#>  0.1850000  0.8060224 12.0000000
```

### Contraction of a lenient decision-maker’s released set

[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md):
Outcomes are seen only for the cases a decision-maker released, so a
rule that would release someone the decision-maker detained cannot be
scored. A rule that only detains more of those the most lenient
decision-makers released can:
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md)
starts from the released set of the most lenient leniency group, detains
more of it in order of a priority score (predicted risk), and compares
the release and outcome rates it reaches with those of each stricter
group, at the same detention and at the same outcome rate (Kleinberg et
al. 2018, IV.B, Figure V, Tables III and VI, Figure VI). Decision-makers
can be judges, magistrates, caseworkers or any other people who decide;
the leniency groups are given (`len`) or formed within cells from `dm`
and `strata`.

``` r

set.seed(2)
n <- 3000
cell <- sample(paste0("c", 1:6), n, TRUE)
dm <- paste0(cell, "-", sample(1:5, n, TRUE))
risk <- runif(n)
len <- 0.5 + 0.08 * as.numeric(substring(dm, 4))
rel <- runif(n) < len * (1.2 - risk)
y <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
r <- cntrct(y, rel, risk, dm = dm, strata = cell)
r$cmp[, c("grp", "djail", "dcrime", "rcrime", "xcrime", "jratio")]
#>   grp      djail     dcrime     rcrime     xcrime    jratio
#> 1   2 0.03683106 0.02154527 0.01710420 0.04127213 1.1205796
#> 2   3 0.07957210 0.02235794 0.03641882 0.04208480 0.5288889
#> 3   4 0.12579876 0.01607238 0.05614568 0.03579923 0.2845754
#> 4   5 0.17659808 0.04102556 0.06980273 0.09413633 0.5330541
```

### A release rule that reranks everyone, with imputation and a bound

[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md):
A rule that releases by predicted risk alone releases some cases the
decision-makers detained, whose outcomes were never seen.
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)
scores such a rule as Kleinberg et al. (2018, IV.C, Table IV) do: the
outcomes of released cases are used as seen; a detained case the rule
releases gets its imputed risk up to the release rate of the most
lenient decision-makers in its bin of imputed risk, and min(1, alpha v)
beyond it, for a grid of alpha from 1 (selection on observables) to
`Inf` (every such case fails). The rule releases the cases of lowest
`risk` up to the decision-makers’ release rate (its outcome rate is
reported) and up to their outcome rate (its release rate is reported),
or is given as `rule`.

``` r

set.seed(5)
n <- 2000
risk <- runif(n)
rel <- runif(n) < 1 - 0.6 * risk
y <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
rernkr(y, rel, risk, imp = risk / 2, alpha = c(1, 2, Inf))$tab
#>   y alpha    rj    cj      crel unobs    rcrime
#> 1 y     1 0.695 0.148 0.1250368 0.147 0.7632860
#> 2 y     2 0.695 0.148 0.1590735 0.147 0.6741579
#> 3 y   Inf 0.695 0.148 0.2380000 0.147 0.5390000
```

### The predicted decision-maker and a decomposition of the gap

[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md):
A model of the decisions themselves, J(x): the predicted probability of
release from the characteristics, fitted to the decisions only (never
the outcomes), averages away the decision-makers’ inconsistency.
[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md)
compares four release rules at the decision-makers’ release rate, each
scored by
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)’s
imputation: the decision-makers themselves, the predicted decision-maker
(release the highest J), the predicted decision-maker’s groups of cases
ranked by mean predicted risk, and the rule that ranks by predicted
risk; and splits the gap between the first and the last into three
shares (Kleinberg et al. 2018, VI.C.3).

``` r

set.seed(7)
n <- 2000
x <- runif(n)
noise <- rnorm(n)
jhat <- plogis(2 - 3 * x)
rel <- runif(n) < plogis(2 - 3 * x + noise)
y <- ifelse(rel, rbinom(n, 1, x / 2), NA)
jdgdm(y, rel, x / 2, jhat)
#> jdgdm: at release rate 0.5895, alpha 1
#>         cj         cJ         cG         cd 
#> 0.12700000 0.08809295 0.08793238 0.08809295 
#>        incon        order       struct 
#>  1.000000000  0.004127106 -0.004127106
```

### A lock-box hold-out by decision-maker and time, and a random split

[`lckbox()`](https://rootcoder007.github.io/crimlab/reference/lckbox.md):
Kleinberg et al. (2018, II.B, Figure I) kept a “lock-box” of cases that
no analysis touched until the final draft: every case of a random set of
judges, a random set of the other cases, and every case of the last six
months; the rest was split at random into training (40%), imputation
(40%) and test (20%) sets.
[`lckbox()`](https://rootcoder007.github.io/crimlab/reference/lckbox.md)
gives each case its part by the same scheme, reproducibly from a seed;
the clusters can be any decision-makers, courts or areas.

``` r

j <- rep(paste0("j", 1:20), each = 25)
day <- rep(1:25, 20)
r <- lckbox(clus = j, time = day, after = 22, seed = 4)
r$tab
#>    part   n
#> 1  lock 144
#> 2 train 143
#> 3   imp 142
#> 4  test  71
r$held
#> [1] "j7" "j9"
```

## Life course and the justice pipeline

### The age-crime curve of a mixture of offender types

[`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md):
The aggregate age-crime curve is the share-weighted mean of the curves
of latent types (adolescence-limited, life-course persistent, and so
on), and one aggregate curve fits many mixtures: the aggregate alone
cannot tell one type from several (Moffitt 1993; Gottfredson and Hirschi
1990). What does tell them apart is the covariance of an individual’s
offending at two ages: with one type it is 0 (given the type, ages are
independent), with several it is the covariance across types of their
curves at the two ages, which `cov` gives for every pair of ages. With a
panel of individuals observed at two ages, the observed covariance and
its permutation test say whether one type is enough. See
`proof("agemix")`.

``` r

ages <- 12:30
al <- dnorm(ages, 17, 2)
lcp <- rep(0.08, length(ages))
r <- agemix(cbind(al = al, lcp = lcp), c(0.8, 0.2), ages)
r$cov["15", "25"]
#> [1] -0.0005241738
```

``` r

plot(r)
```

![](courts-and-life-course_files/figure-html/agemix-plot-1.png)

### Cumulative risk of a first event by age

[`cumrsk()`](https://rootcoder007.github.io/crimlab/reference/cumrsk.md):
The share of a birth cohort that has had a first arrest, conviction or
prison admission by each age, from first events by age and the
population: the hazard at each age is the first events over those still
without one, and the cumulative risk is one minus the product of the
complements (Bonczar 2003; Pettit and Western 2004). With death rates
the first events count only among the cohort still alive, and no
interval is given.

``` r

cumrsk(18:22, c(120, 100, 80, 60, 40), rep(10000, 5))
#> cumrsk: cumulative risk of a first event by age
#>  age      hazard atrisk cumrisk         lo         hi
#>   18 0.012000000  10000   0.012 0.01004398 0.01433418
#>   19 0.010121457   9880   0.022 0.01930320 0.02506872
#>   20 0.008179959   9780   0.030 0.02683363 0.03353352
#>   21 0.006185567   9700   0.036 0.03252480 0.03983882
#>   22 0.004149378   9640   0.040 0.03633450 0.04402677
```

``` r

res <- cumrsk(18:22, c(120, 100, 80, 60, 40), rep(10000, 5))
plot(res)
```

![](courts-and-life-course_files/figure-html/cumrsk-plot-1.png)

### Age-period-cohort model by the intrinsic estimator

[`apcie()`](https://rootcoder007.github.io/crimlab/reference/apcie.md):
Asks how much of the change in a rate (arrests, imprisonment,
victimisation per head) over the years belongs to age, to the period and
to the generation (cohort) people were born into.

``` r

# arrests by five-year age group (rows) and five-year period (columns)
set.seed(11)
ag <- c(-1, 0.5, 0.2, -0.3, -0.6)
pe <- c(-0.2, 0, 0.1, 0.1)
co <- seq(-0.4, 0.4, length.out = 8)
ck <- outer(1:5, 1:4, function(i, j) j - i + 5)
eta <- outer(ag, pe, "+") + matrix(co[ck], 5)
pop <- matrix(1e5, 5, 4)
y <- matrix(rpois(20, pop * exp(-6 + eta)), 5,
            dimnames = list(c("15-19", "20-24", "25-29", "30-34", "35-39"),
                            c(2000, 2005, 2010, 2015)))
apcie(y, pop)
#> apcie: 5 ages, 4 periods, 8 cohorts; deviance 7.1182 on 6 df
#>         term level           est         se           lo           hi
#>  (Intercept)       -6.2524461958 0.02235638 -6.296263896 -6.208628495
#>          age 15-19 -0.5967910284 0.04565097 -0.686265286 -0.507316770
#>          age 20-24  0.8181347740 0.02738804  0.764455203  0.871814345
#>          age 25-29  0.4571013806 0.03144387  0.395472536  0.518730225
#>          age 30-34 -0.1427156034 0.03780542 -0.216812864 -0.068618343
#>          age 35-39 -0.5357295228 0.04059046 -0.615285353 -0.456173692
#>       period  2000 -0.3837793842 0.03014061 -0.442853889 -0.324704880
#>       period  2005 -0.0003931638 0.02913733 -0.057501287  0.056714960
#>       period  2010  0.1501259914 0.02581925  0.099521189  0.200730794
#>       period  2015  0.2340465566 0.02873443  0.177728103  0.290365010
#>       cohort     1  0.1133769341 0.07568888 -0.034970536  0.261724405
#>       cohort     2 -0.1340621684 0.06597129 -0.263363521 -0.004760816
#>       cohort     3 -0.0913148531 0.05301973 -0.195231623  0.012601917
#>       cohort     4 -0.0613495318 0.04112454 -0.141952150  0.019253087
#>       cohort     5 -0.0350107914 0.03827002 -0.110018660  0.039997077
#>       cohort     6  0.0636191215 0.03380790 -0.002643152  0.129881395
#>       cohort     7  0.0937161963 0.03550707  0.024123611  0.163308782
#>       cohort     8  0.0510250929 0.08760061 -0.120668942  0.222719128
```

``` r

res <- apcie(y, pop)
plot(res)
```

![](courts-and-life-course_files/figure-html/apcie-plot-1.png)

### Rates between stages of the justice pipeline

[`jpipe()`](https://rootcoder007.github.io/crimlab/reference/jpipe.md):
Cases moving from one stage to the next (charges to convictions,
admissions to releases) take time, so a rate of this period’s outflow
over this period’s inflow mixes cohorts.
[`jpipe()`](https://rootcoder007.github.io/crimlab/reference/jpipe.md)
divides the numerator summed over a window by the denominator summed
over the same window moved back by the lag between the stages.

``` r

jpipe(num = c(5, 7, 6, 9, 8, 10), den = c(20, 22, 19, 25, 24, 26),
      win = 3, lag = 1)
#> jpipe: lagged rates between stages
#>  group index num den      rate
#>    all     1  NA  NA        NA
#>    all     2  NA  NA        NA
#>    all     3  18  NA        NA
#>    all     4  22  61 0.3606557
#>    all     5  23  66 0.3484848
#>    all     6  27  68 0.3970588
```

``` r

res <- jpipe(num = c(5, 7, 6, 9, 8, 10), den = c(20, 22, 19, 25, 24, 26),
             win = 3, lag = 1)
plot(res)
```

![](courts-and-life-course_files/figure-html/jpipe-plot-1.png)

### Group-based trajectory model for counts

[`zgll()`](https://rootcoder007.github.io/crimlab/reference/zgll.md),
[`zgem()`](https://rootcoder007.github.io/crimlab/reference/zgll.md):
The finite mixture of Nagin (1999) for counts over time, zero-inflated
Poisson within groups (Lambert 1992; Nielsen et al. 2014): unit `i`
belongs to group `k` with probability `prob[k]`; given `k`, its counts
are independent Poisson with log mean off + x_t’ beta_k and, when `z` is
given, zero with extra probability plogis(z_t’ gamma_k).
[`zgll()`](https://rootcoder007.github.io/crimlab/reference/zgll.md)
evaluates the log-likelihood and the posterior memberships;
[`zgem()`](https://rootcoder007.github.io/crimlab/reference/zgll.md)
fits by a generalised EM from the values given (the log-likelihood never
decreases). One start per call: the model has local maxima, so several
starts are the caller’s loop, and the number of groups is the caller’s
choice (compare the log-likelihoods with a penalty such as BIC).

``` r

set.seed(1)
x <- cbind(1, (1:6 - 3.5) / 2.5)
b <- cbind(c(0.5, -1), c(1.5, 0.5))
y <- t(vapply(rep(1:2, each = 50),
              function(k) rpois(6, exp(x %*% b[, k])), integer(6)))
f <- zgem(y, x, par = b + 0.2, prob = c(0.5, 0.5))
f$par
#>            [,1]     [,2]
#> [1,]  0.4069311 1.530861
#> [2,] -1.1301323 0.481301
```

### Group-based multivariate trajectories

[`mvtll()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md),
[`mvtem()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md):
The group-based trajectory model with several normal indicators per unit
(Nagin 1999; Magrini 2022): given group `k`, the `r` indicators of a
unit at period `t` are multivariate normal with mean B_k’ x_t and
covariance `S_k`, independently over periods.
[`mvtll()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)
evaluates the log-likelihood and posterior memberships;
[`mvtem()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)
fits by EM with closed-form steps from the values given. A period with
any missing indicator is left out for that unit.

``` r

set.seed(1)
x <- cbind(1, 1:5)
y <- array(rnorm(40 * 5 * 2), c(40, 5, 2))
y[1:20, , 1] <- y[1:20, , 1] + 3
b <- array(c(0, 0, 0, 0, 3, 0, 0, 0), c(2, 2, 2))
s <- array(diag(2), c(2, 2, 2))
mvtem(y, x, b, s, prob = c(0.5, 0.5))$prob
#> [1] 0.5000024 0.4999976
```

### Reshape a wide panel to one row per person and period, and back

[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md):
A panel survey is often released wide: one row per person and one column
per item and period, the period written in the column’s name, as
`DESTROY_CY14`, `ASSAULT_CY15` (an item, a separator `"_"`, a prefix
`"CY"` and the period, here the calendar year in which the respondent
was 14 and 15 in the recidivism file of the National Longitudinal Survey
of Youth 1997, ICPSR 34562).
[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
turns such a table into one row per person and period, with one column
per item: the form that
[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
and
[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
take. With `long = FALSE` it does the reverse.

``` r

d <- data.frame(
  PUBID = 1:3, SEX = c("(1) Male", "(2) Female", "(1) Male"),
  DESTROY_CY14 = c("(0) No", "(1) Yes", ""),
  DESTROY_CY15 = c("(1) Yes", "(0) No", "(0) No"),
  ASSAULT_CY15 = c("(0) No", "", "(1) Yes")
)
l <- wdlng(d, id = "PUBID", keep = "SEX")
l
#>   PUBID time SEX DESTROY ASSAULT
#> 1     1   14   1       0      NA
#> 2     1   15   1       1       0
#> 3     2   14   2       1      NA
#> 4     2   15   2       0      NA
#> 5     3   14   1      NA      NA
#> 6     3   15   1       0       1
attr(wdlng(d, id = "PUBID"), "unparsed")
#> [1] "SEX"
wdlng(l, id = "PUBID", keep = "SEX", long = FALSE)
#>   PUBID SEX DESTROY_CY14 DESTROY_CY15 ASSAULT_CY14 ASSAULT_CY15
#> 1     1   1            0            1           NA            0
#> 2     2   2            1            0           NA           NA
#> 3     3   1           NA            0           NA            1
try(wdlng(d, id = "ID"))
#> Error : wdlng: no column named ID.
```

### Criminal careers from a person-period table

[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md):
The criminal career paradigm splits the volume of crime into who takes
part (participation), how often those who take part offend (frequency),
when they start (onset), how long they go on (career length) and when
they stop (desistance), and asks how the offences are spread over people
(Blumstein, Cohen, Roth and Visher 1986; Piquero, Farrington and
Blumstein 2003).
[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
computes these from one row per person and period (a year, or an age),
with the number of offences in the period, or 0 and 1 for none and some:
the long form
[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
makes from a wide panel.

``` r

d <- data.frame(
  id = rep(1:4, each = 6), age = rep(14:19, 4),
  n = c(0, 1, 2, 0, 0, 0,  0, 0, 0, 0, 0, 0,
        1, 3, 2, 4, 1, 2,  0, NA, 1, 0, NA, NA)
)
r <- crcar(d, id = "id", y = "n", time = "age", k = 2)
r$per
#>   id nobs first last  ever onset lastoff career active total   lambda gap chronic
#> 1  1    6    14   19  TRUE    15      16      1      2     3 1.500000   1   FALSE
#> 2  2    6    14   19 FALSE    NA      NA     NA      0     0       NA  NA   FALSE
#> 3  3    6    14   19  TRUE    14      19      5      6    13 2.166667   1    TRUE
#> 4  4    3    14   17  TRUE    16      16      0      1     1 1.000000  NA   FALSE
#>     status
#> 1 desisted
#> 2    never
#> 3   active
#> 4   active
r$pop
#>   time n off      prev       cum   lambda      rate
#> 1   14 4   1 0.2500000 0.2500000 1.000000 0.2500000
#> 2   15 3   2 0.6666667 0.6666667 2.000000 1.3333333
#> 3   16 4   3 0.7500000 0.7500000 1.666667 1.2500000
#> 4   17 4   1 0.2500000 0.7500000 4.000000 1.0000000
#> 5   18 3   1 0.3333333 0.6666667 1.000000 0.3333333
#> 6   19 3   1 0.3333333 0.6666667 2.000000 0.6666667
r$stat
#>   persons offenders      prev    lambda      mean   chronic  chrshare      gini 
#> 4.0000000 3.0000000 0.7500000 1.8888889 5.6666667 1.0000000 0.7647059 0.6029412
try(crcar(d, id = "id", y = "n", time = "age", k = 0))
#> Error : crcar: `k` must be at least 1.
```

``` r

plot(r)
```

![](courts-and-life-course_files/figure-html/crcar-plot-1.png)

### Group-based trajectory model

[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md):
Group-based trajectory model

``` r

set.seed(7)
age <- 12:24
lam <- list(low = exp(-2 + 0 * age), peak = exp(1 - 0.08 * (age - 17)^2))
d <- do.call(rbind, lapply(1:60, function(i) {
  g <- if (i <= 40) "low" else "peak"
  data.frame(id = i, age = age, n = rpois(length(age), lam[[g]]))
}))
r <- gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 2)
r$groups
#>   group     share         se  n     avepp          occ
#> 1     1 0.6666015 0.06086996 40 0.9999023 5.117587e+03
#> 2     2 0.3333985 0.06086996 20 1.0000000 2.121320e+08
r$stat[c("loglik", "bic", "entropy")]
#>       loglik          bic      entropy 
#> -581.0722311 1190.8048741    0.9993013
head(r$post)
#>   id        p1           p2 group
#> 1  1 0.9999976 2.380275e-06     1
#> 2  2 0.9996024 3.976283e-04     1
#> 3  3 0.9999996 4.072210e-07     1
#> 4  4 0.9999771 2.290185e-05     1
#> 5  5 1.0000000 3.688895e-08     1
#> 6  6 1.0000000 3.688895e-08     1
try(gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 9))
#> Error : gbtrj: `deg` must be between 0 and 5.
```

``` r

plot(r)
```

![](courts-and-life-course_files/figure-html/gbtrj-plot-1.png)

### Dynamic random-effects probit: state dependence against heterogeneity

[`dynprb()`](https://rootcoder007.github.io/crimlab/reference/dynprb.md):
People who offended (or were victimised) last period are more likely to
do so this period. Either the event itself changes what follows (state
dependence: contagion in a criminal career, the boost of repeat
victimisation), or the same people are at higher risk throughout
(heterogeneity: the flag), and a regression on the lagged outcome alone
cannot tell which (Heckman 1981; Nagin and Paternoster 2000).
[`dynprb()`](https://rootcoder007.github.io/crimlab/reference/dynprb.md)
fits the dynamic probit with a random intercept for each person by
maximum likelihood, with Wooldridge’s (2005) treatment of the first
period, and reports the coefficient and the average partial effect of
the lagged outcome net of the heterogeneity, the share of the variance
that is heterogeneity, the test that there is none, and the pooled
probit for comparison.

``` r

set.seed(6)
n <- 300
nt <- 6
a <- rnorm(n, 0, 0.8)
d <- data.frame(id = rep(1:n, each = nt), wave = rep(1:nt, n),
                job = rbinom(n * nt, 1, 0.6))
d$y <- 0
for (i in seq_len(nrow(d))) {
  lag <- if (d$wave[i] == 1) 0 else d$y[i - 1]
  d$y[i] <- as.numeric(-0.8 + 0.5 * lag - 0.4 * d$job[i] + a[d$id[i]] +
                         rnorm(1) > 0)
}
r <- dynprb(d, id = "id", y = "y", time = "wave", x = "job")
r
#> dynprb: 300 persons, 1500 person-periods; log-likelihood -643.3063
#>         term        est         se       rse         z            p         lo
#>          lag  0.8562171 0.13762197 0.1425959  6.221515 4.923778e-10  0.5864830
#>          job -0.3786135 0.09433205 0.0858298 -4.013626 5.979316e-05 -0.5635009
#>  (Intercept) -0.8461813 0.15843164 0.1562904 -5.340987 9.244188e-08 -1.1567016
#>           y0  0.7627663 0.16279553 0.1707726  4.685425 2.793794e-06  0.4436929
#>        m.job -0.3896010 0.27159918 0.2569162 -1.434470 1.514381e-01 -0.9219256
#>        sigma  0.5526650 0.10925271 0.1096025        NA           NA  0.3385337
#>          hi
#>   1.1259512
#>  -0.1937261
#>  -0.5356610
#>   1.0818397
#>   0.1427236
#>   0.7667964
#> average partial effect of the lagged outcome 0.2319501 (se 0.04974324); pooled probit 0.3877392
#> share of variance from heterogeneity 0.2339739; test of none: chi-square 11.66629, p 0.0003182132
r$ape
#>        est         se        rse         lo         hi       pool 
#> 0.23195010 0.04974324 0.05167855 0.13445514 0.32944507 0.38773924
try(dynprb(d, id = "id", y = "y", time = "wave", x = "nojob"))
#> Error : dynprb: no column named nojob.
```
