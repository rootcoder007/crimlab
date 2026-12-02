# Risk tools and predictive policing

Fairness of a risk score across groups, its calibration, and audits of a
predictive-policing rule.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Differences between groups in a risk tool’s decisions

[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md):
How the share of cases a tool flags (predicts positive) differs between
groups, as a difference and as a ratio against a base group, each with
an interval; with the outcomes, how its true and false positive rates
differ; and the bias amplification score, the largest parity gap times
the Gini coefficient of the groups’ shares.

``` r

set.seed(1)
g <- rep(c("a", "b"), each = 200)
y <- rbinom(400, 1, 0.3)
p <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.25))
r <- fairdf(p, g, y, nboot = 199, seed = 1)
r$tab[, c("group", "ppos", "dp", "dplo", "dphi", "di", "dilo", "dihi")]
#>   group  ppos     dp       dplo        dphi        di      dilo      dihi
#> 1     a 0.435  0.000        NaN         NaN 1.0000000       NaN       NaN
#> 2     b 0.260 -0.175 -0.2640056 -0.08182849 0.5977011 0.4507581 0.7925463
r$sum
#>           di           dp         gini          bas       ginilo       ginihi 
#>  0.597701149 -0.175000000  0.125899281 -0.022032374  0.059494196  0.194227687 
#>        baslo        bashi          aod           eo 
#> -0.054404735 -0.004745647 -0.159044465 -0.202023149
```

## Disparity metrics over time and place

[`tmpaud()`](https://rootcoder007.github.io/crimlab/reference/tmpaud.md):
The disparate impact ratio, the parity gap, the Gini coefficient of the
groups’ shares flagged and the bias amplification score of
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md),
for every city and period, and how far each city’s ratio moves over the
periods (after Barman and Barman 2026).

``` r

set.seed(2)
n <- 600
g <- sample(c("a", "b"), n, TRUE)
per <- sample(c("2024-1", "2024-2", "2024-3"), n, TRUE)
cty <- sample(c("north", "south"), n, TRUE)
pr <- c(south = 0.2, north = 0.3)[cty]
pr[g == "a"] <- 0.4
p <- rbinom(n, 1, pr)
tmpaud(p, g, per, cty)$cities
#>    city ncell        di          dp       gini          bas     dimin     dimax
#> 1 north     3 0.7754133 -0.09992407 0.06547922 -0.008588778 0.6506747 0.9232143
#> 2 south     3 0.3603946 -0.28545866 0.23780500 -0.069788958 0.2545455 0.4545455
#>       dirng ngt1
#> 1 0.2725396    0
#> 2 0.2000000    0
```

## Calibration audit of a predictive-policing ranking

[`calaud()`](https://rootcoder007.github.io/crimlab/reference/calaud.md):
Does the order in which an algorithm ranks areas by predicted risk match
the order of what was later recorded there, and does the disagreement
follow the areas’ demographic make-up?
[`calaud()`](https://rootcoder007.github.io/crimlab/reference/calaud.md)
ranks the areas both ways, measures the agreement by Spearman’s
correlation, and gives each group the mean gap between its areas’ two
ranks, with a permutation test. It generalises the district-level
analysis of the SciencesPo predictive-policing study of Chicago
(Lacherade et al. 2021) to any place: the five columns of the audit are
`area`, `risk`, `outcome`, `group` and `population`.

``` r

set.seed(3)
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)
# the recorded outcome is `det`: the incidents that were detected
r <- calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)
r$groups
#>   group  n gap     p
#> 1     A 12 -12 0.002
#> 2     B 12  12 0.002
r$spear
#>           rho             s           pex             t            pt 
#> -7.400000e-01  4.002000e+03  5.640811e-05 -5.160381e+00  3.575934e-05
```

## A risk score’s spread across groups

[`scrdsp()`](https://rootcoder007.github.io/crimlab/reference/scrdsp.md):
Each group’s number of cases, mean, median and standard deviation of a
score, each mean’s gap to a reference group with its interval, and the
one-way analysis of variance of the score on group, with Welch’s (1951)
test, which does not assume equal variances.

``` r

set.seed(7)
g <- rep(c("x", "y", "z"), c(40, 40, 20))
s <- rnorm(100, c(x = 0, y = 0.5, z = 1)[g])
scrdsp(s, g)
#> $tab
#>   group  n      mean    median        sd       gap        se          lo        hi
#> 1     x 40 0.2708131 0.1684252 1.0461883 0.0000000       NaN         NaN       NaN
#> 2     y 40 0.6225100 0.6625734 0.9275965 0.3516969 0.2144616 -0.07395004 0.7773438
#> 3     z 20 0.9068368 0.7723597 0.8266946 0.6360236 0.2626607  0.11471478 1.1573325
#> 
#> $anova
#>           f         df1         df2           p 
#>  3.18629701  2.00000000 97.00000000  0.04568425 
#> 
#> $welch
#>           f         df1         df2           p 
#>  3.31086371  2.00000000 54.14739082  0.04400091 
#> 
#> $spread
#> [1] 0.6360236
#> 
#> $ref
#> [1] "x"
```

## Individual fairness: a Lipschitz audit

[`lipaud()`](https://rootcoder007.github.io/crimlab/reference/lipaud.md):
Dwork et al. (2012) ask that similar individuals be treated similarly:
that the gap between two people’s scores be at most `lip` times the
distance between them, for a distance that says who is alike for the
task.
[`lipaud()`](https://rootcoder007.github.io/crimlab/reference/lipaud.md)
checks the given pairs against that rule and reports the smallest
constant the scores satisfy on them.

``` r

x <- c(1, 2, 2.5, 6)
h <- c(0.10, 0.20, 0.60, 0.65)
# scores on a scale of 0 to 1 against distances in years
lipaud(h, dist(x), lip = 0.2)
#> $lreq
#> [1] 0.8
#> 
#> $nviol
#> [1] 2
#> 
#> $rate
#> [1] 0.3333333
#> 
#> $ok
#> [1] FALSE
#> 
#> $maxgap
#> [1] 0.55
#> 
#> $worst
#> [1] 2 3
#> 
#> $pairs
#>   i j   d  gap      ratio  viol
#> 1 1 2 1.0 0.10 0.10000000 FALSE
#> 2 1 3 1.5 0.50 0.33333333  TRUE
#> 3 1 4 5.0 0.55 0.11000000 FALSE
#> 4 2 3 0.5 0.40 0.80000000  TRUE
#> 5 2 4 4.0 0.45 0.11250000 FALSE
#> 6 3 4 3.5 0.05 0.01428571 FALSE
```

## A true base rate behind a noisily recorded one

[`nsbnd()`](https://rootcoder007.github.io/crimlab/reference/nsbnd.md):
A recorded outcome is often a proxy: a rearrest for a reoffence, a
recorded crime for one committed.

``` r

# rearrest rates of two groups; up to 10% false positives, 20% missed
nsbnd(c(a = 0.35, b = 0.55), a = 0.10, b = 0.20)
#> $bnd
#>   rate pobs        lo     hi     width
#> 1    a 0.35 0.2777778 0.4375 0.1597222
#> 2    b 0.55 0.5000000 0.6875 0.1875000
#> 
#> $pairs
#>   i j   ord  bd
#> 1 a b lower 0.3
# with up to 40% missed, the order is no longer identified
nsbnd(c(a = 0.35, b = 0.55), a = 0.05, b = 0.40)$pairs
#>   i j       ord    bd
#> 1 a b undecided 0.335
# known noise rates give the true rate itself
nsbnd(0.4 * 0.8 + 0.6 * 0.1, a = c(0.1, 0.1), b = c(0.2, 0.2))$bnd
#>   rate pobs  lo  hi width
#> 1    1 0.38 0.4 0.4     0
```

## The false positive rate the other rates imply

[`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md):
The false positive rate the other rates imply

``` r

# the same ppv and fnr, different base rates: different fpr
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)
#>         a         b 
#> 0.2142857 0.5000000
```

## Which pairs a noisy ranking orders

[`rnkres()`](https://rootcoder007.github.io/crimlab/reference/rnkres.md):
Which pairs a noisy ranking orders

``` r

rnkres(c(a = 0.2, b = 0.35, c = 0.8), hw = c(0.1, 0.1, 0.05))
#> $id
#>       a     b    c
#> a    NA FALSE TRUE
#> b FALSE    NA TRUE
#> c  TRUE  TRUE   NA
#> 
#> $npair
#> [1] 3
#> 
#> $nunid
#> [1] 1
#> 
#> $share
#> [1] 0.3333333
#> 
#> $res
#> [1] 0.2
```

## Oaxaca-Blinder decomposition of a gap between two groups

[`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md):
Splits the gap in mean outcome between two groups (a sentence length
between two groups of defendants, say) into the part their covariates’
means account for and the part they do not, by least squares in each
group (Oaxaca 1973; Blinder 1973), with delta-method standard errors
(Jann 2008).

``` r

set.seed(3)
g <- rep(c("a", "b"), each = 200)
sev <- rnorm(400, ifelse(g == "a", 5, 4))
pri <- rpois(400, ifelse(g == "a", 2, 1))
len <- 2 + 0.8 * sev + 0.5 * pri + (g == "a") + rnorm(400)
r <- oaxbd(len, data.frame(sev, pri), g, ref = "b")
r$dec
#>     part        est        se         lo        hi
#> 1    gap 2.23260343 0.1384465  1.9612533 2.5039535
#> 2    exp 1.40297787 0.1668697  1.0759193 1.7300365
#> 3  unexp 0.82962555 0.1680470  0.5002595 1.1589916
#> 4   expa 1.43218736 0.1341264  1.1693045 1.6950703
#> 5 unexpa 0.80041606 0.1344082  0.5369809 1.0638512
#> 6  endow 1.40297787 0.1668697  1.0759193 1.7300365
#> 7   coef 0.80041606 0.1344082  0.5369809 1.0638512
#> 8  inter 0.02920949 0.1641780 -0.2925734 0.3509924
```

## Simulated records with a known disparity

[`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md):
Incidents in segregated areas, whose true occurrence is the same for
every group but whose recording, and the risk an algorithm predicts for
them, differ by group by a set amount: data on which an audit’s answer
is known (after Barman and Barman 2026). The first group is the
reference.

``` r

d <- fairsim(2000, seed = 1)
head(d)
#>   area group truth det     risk
#> 1   10     B     0   0 379.1753
#> 2    2     B     0   1 324.0614
#> 3   10     B     0   1 280.4492
#> 4    1     A     0   0 312.1302
#> 5    6     B     1   0 326.8925
#> 6    8     B     0   1 304.4651
# the injected ratio is 1 - 0.5
fairdf(d$det, d$group, base = "A")$tab[, c("group", "di", "dilo", "dihi")]
#>   group        di      dilo      dihi
#> 1     A 1.0000000       NaN       NaN
#> 2     B 0.5751675 0.4849938 0.6821069
```

## Noisy-OR detection by patrols

[`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md):
The chance that an incident is seen by patrols when each officer within
`radius` of it sees it independently with probability `p`: with `k`
officers in range, `1 - (1 - p)^k` (the detection model of Barman and
Barman 2026). With `draw = TRUE`, one detection outcome is drawn for
each incident. A model of who is seen, under stated assumptions; how
patrols are actually placed and how much they see are matters of fact
the model does not settle.

``` r

set.seed(1)
inc <- matrix(runif(20), ncol = 2)
off <- matrix(runif(10), ncol = 2)
nordet(inc, off, radius = 0.3, p = 0.7)
#>    k prob
#> 1  2 0.91
#> 2  2 0.91
#> 3  0 0.00
#> 4  2 0.91
#> 5  1 0.70
#> 6  2 0.91
#> 7  0 0.00
#> 8  0 0.00
#> 9  1 0.70
#> 10 1 0.70
```

## Fairness metrics of a binary risk tool by group

[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md):
The confusion matrix of a risk score cut at `cut` within each group, and
the usual rates computed from it: accuracy, sensitivity (true positive
rate), specificity, false positive and false negative rates, positive
and negative predictive values, the share and number predicted positive
and the Matthews correlation, each with its ratio to the base group and,
for the first eight, a Wilson score interval (Wilson 1927). A case is
predicted positive when its score exceeds its group’s `cut`. No single
metric defines fairness, and when base rates differ between groups the
error rates and the predictive values cannot all be equal at once
(Chouldechova 2017); the table shows which differ, not which should not.

``` r

set.seed(1)
g <- rep(c("a", "b"), each = 100)
y <- rbinom(200, 1, ifelse(g == "a", 0.3, 0.5))
s <- plogis(rnorm(200, ifelse(y == 1, 0.8, -0.8)))
fair(s, y, g)$met
#>   group acc       tpr       tnr       fpr       fnr       ppv       npv ppos npos
#> 1     a 0.8 0.8125000 0.7941176 0.2058824 0.1875000 0.6500000 0.9000000 0.40   40
#> 2     b 0.8 0.8148148 0.7826087 0.2173913 0.1851852 0.8148148 0.7826087 0.54   54
#>         mcc      fnfp
#> 1 0.5776155 0.4285714
#> 2 0.5974235 1.0000000
# a cut per group, and bootstrap ends of the ratios
r <- fair(s, y, g, cut = c(0.5, 0.6), nboot = 199, seed = 1)
r$rat[, c("group", "fpr", "fnfp")]
#>   group       fpr     fnfp
#> 1     a 1.0000000 1.000000
#> 2     b 0.7391304 4.333333
r$rlo[, c("group", "fpr", "fnfp")]
#>   group       fpr fnfp
#> 1     a       NaN  NaN
#> 2     b 0.2822829  1.2
```

## Sampling Shapley values of single predictions

[`xpshap()`](https://rootcoder007.github.io/crimlab/reference/xpshap.md):
Shares out one person’s prediction among the inputs: the Shapley value
of input `j` is its contribution averaged over every order in which the
inputs could be revealed, the inputs not yet revealed taking values from
the rows of `x` (the reference data). Strumbelj and Kononenko (2014)
estimate it by sampling: each sample draws an order of the inputs and a
row `w` of `x`, and takes the prediction at the person’s values on `j`
and the inputs before it (`w`’s on the rest) less the prediction with
`j` too taken from `w`. The value is the mean over `nsamp` samples, its
standard error their standard deviation over `sqrt(nsamp)`. Over all the
inputs the values add up, in expectation, to the person’s prediction
less the mean prediction over `x`.

``` r

set.seed(5)
x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
xpshap(x, f, newx = x[1:2, ], nsamp = 100)
#> xpshap: sampling Shapley values, 100 samples each; mean prediction 0.2695
#>        pred       prior         age
#>  0.09888651 -0.10661348 -0.06044138
#>  0.27926231  0.07142368 -0.05804795
```

``` r

res <- xpshap(x, f, newx = x[1:2, ], nsamp = 100)
plot(res)
```

![](risk-tools_files/figure-html/xpshap-plot-1.png)

## Accumulated local effects of one input

[`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md):
The effect of one input on a prediction, measured only where the data
are (Apley and Zhu 2020): the range of the column is cut at its
quantiles into intervals, each row’s prediction is taken at the upper
and at the lower edge of its own interval with its other inputs as they
are, the differences are averaged within each interval and accumulated
from the lowest edge. Unlike partial dependence
([`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md))
no row is moved far from where it lies, so an input correlated with
others (prior arrests and age, say) is not credited with their effects.

``` r

set.seed(4)
age <- runif(200, 18, 60)
prior <- rpois(200, (60 - age) / 10)
x <- cbind(prior, age)
f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
xpale(x, f, "age", nbin = 5)
#> xpale: accumulated local effects of age over 5 interval(s)
#>         z         ale
#>  18.12276  0.11761138
#>  26.93682  0.06485629
#>  35.43904  0.01050556
#>  43.48715 -0.03293827
#>  52.64466 -0.06308333
#>  59.85774 -0.07813159
```

``` r

res <- xpale(x, f, "age", nbin = 5)
plot(res)
```

![](risk-tools_files/figure-html/xpale-plot-1.png)

## Ceteris paribus profiles of single rows

[`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md):
The prediction for one person as one input moves over a grid while the
person’s other inputs stay as they are: what the risk tool would have
said had only that input been different. One profile per row of `newx`;
over all the rows of `x` the profiles are the individual conditional
expectation curves of Goldstein et al. (2015), and their mean is the
partial dependence of
[`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md).
A steep profile on a protected or proxy input is a decision that turns
on that input alone.

``` r

set.seed(3)
x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
xpcp(x, f, "prior", newx = x[1:2, ], grid = c(0, 2, 4, 6))
#> xpcp: ceteris paribus profiles of 2 row(s) over 4 values of prior
#>       pred         lo        hi
#>  0.1186177 0.07546754 0.6211458
#>  0.2891560 0.08321185 0.6457738
```

``` r

res <- xpcp(x, f, "prior", newx = x[1:2, ], grid = c(0, 2, 4, 6))
plot(res)
```

![](risk-tools_files/figure-html/xpcp-plot-1.png)

## Partial dependence of a prediction function on one input

[`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md):
The average prediction when one input is set to a value for every row
and the others keep their values (Friedman 2001, sec. 8.2): at each
value `g` of a grid, the mean of the predictions with column `v` set to
`g` in every row.

``` r

set.seed(2)
x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
xppdp(x, f, "age", grid = 5)
#> xppdp: partial dependence on age, averaged over 100 rows
#>      grid        pd
#>  18.57225 0.3701719
#>  28.72549 0.3092730
#>  38.87872 0.2541271
#>  49.03196 0.2055543
#>  59.18520 0.1638529
```

``` r

res <- xppdp(x, f, "age", grid = 5)
plot(res)
```

![](risk-tools_files/figure-html/xppdp-plot-1.png)

## Permutation importance of a prediction function

[`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md):
How much worse a risk tool predicts when one of its inputs is made
useless: the column is shuffled across the rows, which keeps its
distribution but breaks its link with the outcome and with the other
columns, and the loss of the predictions against `y` is measured again
(Breiman 2001; Fisher, Rudin and Dominici 2019, who call the ratio the
model reliance). Each column is shuffled `nrep` times and the mean and
the standard deviation of the increases are reported.

``` r

set.seed(1)
x <- cbind(prior = rpois(200, 2), age = runif(200, 18, 60),
           noise = rnorm(200))
y <- 0.3 * x[, "prior"] - 0.02 * x[, "age"] + rnorm(200, sd = 0.5)
f <- function(m) 0.3 * m[, "prior"] - 0.02 * m[, "age"]
xpimp(x, f, y, nrep = 5)
#> xpimp: permutation importance, 5 shuffles per column; loss se (increase), 0.2852 before shuffling
#>   term       imp         sd
#>  prior 0.3260732 0.02932846
#>    age 0.1047989 0.01306672
#>  noise 0.0000000 0.00000000
xpimp(x, "glm", y, nrep = 5, lctl = list(nfold = 2))
#> xpimp: permutation importance, 5 shuffles per column; loss se (increase), 0.284 before shuffling
#>   term          imp          sd
#>  prior 3.469121e-01 0.031564597
#>    age 1.071655e-01 0.013107077
#>  noise 6.448013e-06 0.000732987
```

``` r

res <- xpimp(x, "glm", y, nrep = 5, lctl = list(nfold = 2))
plot(res)
```

![](risk-tools_files/figure-html/xpimp-plot-1.png)

## Validation of a risk score: discrimination, Brier score, calibration

[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md):
How well does a risk score (an actuarial tool’s level, a predicted
probability of reconviction or of failing to appear) separate the cases
that had the outcome from those that did not, and, when it is a
probability, do the outcomes happen as often as it says?
[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
gives the area under the ROC curve with DeLong’s variance, overall and
by group, the test that two groups’ areas are equal, the paired test of
two scores on the same cases, the Brier score with Murphy’s
decomposition and its reference values, the calibration intercept and
slope, calibration in the large, the expected and maximum calibration
errors, the Hosmer-Lemeshow statistic, the table behind a calibration
plot, the outcome rates in risk bands, and sensitivity, specificity and
the predictive values at given cuts with a cost-weighted error. The
outcome is given as 0/1, or as a time and an event indicator with a
horizon. Report the table at the cut in use as well as the area:
discrimination alone does not show the costs of the two kinds of error
(Berk 2019, sec. 5.4).

``` r

set.seed(3)
n <- 500
g <- sample(c("a", "b"), n, TRUE)
lp <- rnorm(n, -0.5)
y <- rbinom(n, 1, plogis(lp))
p <- plogis(1.4 * lp + 0.2) # too extreme, and too high
r <- rskval(p, y, grp = g, cut = 0.5, cuts = c(0.2, 0.5))
r
#> rskval: 500 cases; area under the ROC curve (95% intervals)
#>  grp   n  n1  n0       auc         se        lo        hi
#>  all 500 199 301 0.7117147 0.02319551 0.6642184 0.7549711
#>    a 250  99 151 0.6651950 0.03448768 0.5946021 0.7290960
#>    b 250 100 150 0.7545333 0.03097765 0.6889309 0.8101140
#> difference of areas between groups:
#>  g1 g2         dif         se         z         p
#>   a  b -0.08933834 0.04635747 -1.927162 0.0539595
#> at the cuts (cost of a missed outcome 1):
#>  grp cut tp fp  tn  fn      sens    senslo    senshi      spec    speclo    spechi
#>  all 0.5 98 70 231 101 0.4924623 0.4210595 0.5640930 0.7674419 0.7155464 0.8139875
#>    a 0.5 42 37 114  57 0.4242424 0.3254762 0.5276638 0.7549669 0.6784212 0.8212316
#>    b 0.5 56 33 117  44 0.5600000 0.4571875 0.6591640 0.7800000 0.7051459 0.8434627
#>        ppv     ppvlo     ppvhi       npv     npvlo     npvhi  cerr
#>  0.5833333 0.5048878 0.6587852 0.6957831 0.6431972 0.7448356 0.342
#>  0.5316456 0.4159522 0.6448955 0.6666667 0.5906547 0.7367853 0.376
#>  0.6292135 0.5202981 0.7292701 0.7267081 0.6509903 0.7938785 0.308
#> risk bands:
#>  grp       band   n events      pred       obs         lo        hi
#>  all     <= 0.2 132     21 0.1101361 0.1590909 0.10125998 0.2328487
#>  all (0.2, 0.5] 200     80 0.3423008 0.4000000 0.33154626 0.4714643
#>  all      > 0.5 168     98 0.6995206 0.5833333 0.50488784 0.6587852
#>    a     <= 0.2  56     10 0.1026505 0.1785714 0.08910095 0.3039716
#>    a (0.2, 0.5] 115     47 0.3462909 0.4086957 0.31794079 0.5042709
#>    a      > 0.5  79     42 0.6914533 0.5316456 0.41595218 0.6448955
#>    b     <= 0.2  76     11 0.1156518 0.1447368 0.07452894 0.2442340
#>    b (0.2, 0.5]  85     33 0.3369025 0.3882353 0.28437845 0.5001163
#>    b      > 0.5  89     56 0.7066815 0.6292135 0.52029811 0.7292701
#> Brier score:
#>  grp     brier         rel      res      unc  zero     scaled
#>  all 0.2145825 0.007718755 0.034036 0.239596 0.398 0.10439862
#>    a 0.2318176 0.013758939 0.020624 0.239184 0.396 0.03079795
#>    b 0.1973474 0.006909946 0.048320 0.240000 0.400 0.17771919
#> calibration:
#>  grp         int     slope         citl        oe        ece          hlp
#>  all -0.14965030 0.6015369 -0.017185382 0.9924316 0.06835763 0.0002894785
#>    a -0.21440773 0.4589611 -0.026280755 0.9880566 0.09588038 0.0019459165
#>    b -0.08995536 0.7416454 -0.007503103 0.9968012 0.05843063 0.1052825002
r$cal[1, c("int", "slope", "citl", "oe")]
#>          int     slope        citl        oe
#> 1 -0.1496503 0.6015369 -0.01718538 0.9924316
op <- par(no.readonly = TRUE)
plot(r)
```

![](risk-tools_files/figure-html/rskval-1.png)

``` r

par(op)
# a tool with four levels, given as a table of counts
lv <- rskval(c(1, 2, 3, 4, 1, 2, 3, 4), rep(0:1, each = 4),
             w = c(120, 90, 60, 20, 10, 25, 40, 35), cut = 2:3,
             cost = 5)
lv$tab
#>   grp bin   n events pred        obs         lo        hi
#> 1 all   1 130     10    1 0.07692308 0.03750331 0.1369151
#> 2 all   2 115     25    2 0.21739130 0.14589728 0.3039643
#> 3 all   3 100     40    3 0.40000000 0.30329477 0.5027908
#> 4 all   4  55     35    4 0.63636364 0.49563145 0.7618616
lv$thr[c("cut", "sens", "spec", "ppv", "npv", "cerr")]
#>   cut      sens      spec       ppv       npv      cerr
#> 1   2 0.6818182 0.7241379 0.4838710 0.8571429 0.3035714
#> 2   3 0.3181818 0.9310345 0.6363636 0.7826087 0.4702381
# the outcome by day 365 from follow-up times
tt <- rexp(n, 0.002 * exp(lp))
cc <- runif(n, 100, 900)
rskval(1 - exp(-0.002 * 365 * exp(lp)), time = pmin(tt, cc),
       event = tt <= cc, at = 365)$cal[c("oe", "slope")]
#>          oe    slope
#> 1 0.9939384 1.000348
# label choice: the same score against rearrest and against
# reconviction, and a count of later contacts by score bin and group
grp <- sample(c("a", "b"), n, TRUE)
off <- rbinom(n, 1, plogis(lp))
rearr <- pmax(off, rbinom(n, 1, ifelse(grp == "b", 0.25, 0.05)))
conv <- off * rbinom(n, 1, 0.8)
cont <- rpois(n, exp(0.5 + lp + 0.6 * (grp == "b")))
ph <- plogis(lp)
rskval(ph, rearr, grp = grp)$cal[c("grp", "oe", "citl")]
#>   grp       oe      citl
#> 1 all 1.221009 0.4257488
#> 2   a 1.071403 0.1334686
#> 3   b 1.352247 0.7058057
rskval(ph, conv, grp = grp)$cal[c("grp", "oe", "citl")]
#>   grp        oe       citl
#> 1 all 0.7561061 -0.5086530
#> 2   a 0.7434226 -0.5154659
#> 3   b 0.7672324 -0.5023259
rskval(ph, off, grp = grp, bins = 4, alt = cont)$altdif
#>   bin g1 g2         dif        se          z            p
#> 1   1  a  b -0.06845085 0.1173377 -0.5833662 5.596468e-01
#> 2   2  a  b -0.49667179 0.1602952 -3.0984816 1.945150e-03
#> 3   3  a  b -1.31168831 0.2565577 -5.1126453 3.176785e-07
#> 4   4  a  b -4.80604134 1.1269055 -4.2648132 2.000695e-05
# calibration by leniency group: the strict judges also see `u`
m <- 3000
len <- sample(c("lenient", "middle", "strict"), m, TRUE)
x <- rnorm(m)
u <- rnorm(m)
fail <- rbinom(m, 1, plogis(-1 + x + u))
out <- ifelse(len == "strict", x + u, x) <
  c(lenient = 1.5, middle = 0.7, strict = 0.7)[len]
fit <- glm(fail ~ x, binomial, subset = out & len == "lenient")
ph <- predict(fit, data.frame(x), type = "response")
rskval(ph[out], fail[out], grp = len[out])$cal[c("grp", "oe", "citl")]
#>       grp        oe          citl
#> 1     all 0.9129802 -1.299215e-01
#> 2 lenient 1.0000000 -4.929415e-14
#> 3  middle 1.0061151  8.450780e-03
#> 4  strict 0.6714978 -5.367977e-01
try(rskval(c(0.1, 0.2), c(1, 1)))
#> Error : rskval: `y` must hold both outcomes, 0 and 1.
```

``` r

plot(lv)
```

![](risk-tools_files/figure-html/rskval-plot-1.png)

## Confusion table read by row and by column, for K classes

[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md):
Cross-tabulates the actual class of each case against the class forecast
for it and reads the table both ways (Berk 2019, sec. 5.4): by row, the
classification accuracy of each actual class (how often cases of that
class were forecast correctly; its complement is the false negative or
false positive rate); by column, the forecasting accuracy of each
forecast class (how often that forecast was right). It adds the base
rate and the use (selection) rate of each class, the ratio of the two
kinds of error for every pair of classes (the relative cost of the
errors that the table implies), the skill of each forecast against
forecasting that class for everyone, the mean loss under a loss matrix,
Wilson or bootstrap intervals, and, with `grp`, the same for each group
with the differences from a base group.

``` r

set.seed(1)
y <- rbinom(400, 1, 0.2)
p <- as.integer(plogis(rnorm(400, 2 * y - 1.5)) > 0.4)
r <- cnftab(y, p)
r
#> Actual class by row, forecast by column
#>             0        1   n   cacc
#> 0    283.0000  45.0000 328 0.8628
#> 1     14.0000  58.0000  72 0.8056
#> nf   297.0000 103.0000 400       
#> facc   0.9529   0.5631           
#> errors 0 as 1 : 1 as 0 = 3.2143
#> accuracy 0.8525, loss 0.1475, skill 0.1806
#> Intervals: wilson, level 0.95
r$pair
#>   group a b nab nba    ratio       lo       hi
#> 1   all 0 1  45  14 3.214286 1.779717 5.805212
g <- rep(c("a", "b"), 200)
cnftab(y, p, g)$dif
#>   group stat class         est          lo         hi
#> 1     b base     0  0.01000000 -0.06559273 0.08550591
#> 2     b base     1 -0.01000000 -0.08550591 0.06559273
#> 3     b  use     0  0.01500000 -0.07050749 0.10022853
#> 4     b  use     1 -0.01500000 -0.10022853 0.07050749
#> 5     b cacc     0  0.03216211 -0.04312819 0.10772535
#> 6     b cacc     1  0.10038610 -0.08613200 0.27753751
#> 7     b facc     0  0.02789116 -0.02323189 0.08234940
#> 8     b facc     1  0.07169811 -0.11657683 0.25253056
```

## Cut-off for a target cost ratio or a cap on the share flagged

[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md):
Finds the cut on a risk score (a case is flagged when its score exceeds
the cut) that delivers what the stakeholders asked for: a target ratio
of the cost of a false negative to the cost of a false positive, a cap
on the share of cases flagged, or both; and reports the confusion table
the cut produces, for all cases and by group, with bootstrap intervals
that carry the uncertainty of choosing the cut.

``` r

set.seed(1)
y <- rbinom(500, 1, 0.2)
s <- plogis(rnorm(500, 1.5 * y - 1.8))
r <- cstcut(s, y, ratio = 5)
r$cut
#> [1] 0.245505
r$tab
#>    group   n tp  fp  tn fn   use       tpr       fpr       ppv       npv fpfn      fpt
#> tp   all 500 74 105 300 21 0.358 0.7789474 0.2592593 0.4134078 0.9345794    5 1.418919
#>    loss
#> tp 0.42
cstcut(s, y, ratio = 5, cap = 0.3)$capped
#> [1] TRUE
cstcut(s, y, cap = 0.1, nboot = 99, seed = 1)$cuthi
#> [1] 0.564444
```

## Case weights that give every group the same base rate

[`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md):
A remedy applied before fitting (Berk 2019, secs. 6.4 and 7.3): weights
for the training cases under which each group has the same share of
positive outcomes, so that a learner fitted with them no longer sees
different base rates. With the pooled base rate as the target these are
the reweighing weights of Kamiran and Calders (2012), which make the
outcome independent of the group. Returns the weights, the base rates
before and after, the effective sample size the weighting leaves, and,
when forecasts are supplied, the table of fairness measures by group
before and after.

``` r

set.seed(1)
g <- rep(c("a", "b"), each = 200)
y <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.2))
r <- eqbase(y, g, ref = "b")
r$fac
#>   group   n  base      fpos     fneg basew      ess      essr
#> 1     a 200 0.415 0.4457831 1.393162 0.185 164.2175 0.8210873
#> 2     b 200 0.185 1.0000000 1.000000 0.185 200.0000 1.0000000
tapply(r$w * y, g, sum) / tapply(r$w, g, sum)
#>     a     b 
#> 0.185 0.185
```

## Cut-offs by group for a common error rate or stated detention rates

[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md):
A remedy applied after fitting: for each group, the rule on a given
score that flags the cases above a group-specific cut, and those at the
cut with a stated probability, so that the group’s false positive rate
(`crit = "fpr"`), true positive rate (`"tpr"`, equality of opportunity
in the sense of Hardt, Price and Srebro 2016) or share flagged (`"use"`,
a detention quota such as the judges’ detention rate for the group,
Kleinberg et al. 2018, sec. V.B) equals a target; or the randomised
rules of least expected cost under equal opportunity (`"opp"`) or
equalised odds (`"odds"`), the post-processing of Hardt, Price and
Srebro (2016) over the convex hulls of the groups’ ROC curves. Returns
the rules, each case’s probability of being flagged, the groups’ ROC
points, the cost and its price against each group’s own best cut, and
the table of fairness measures by group under the new rule and under the
one common cut.

``` r

g <- rep(c("a", "b"), each = 4)
s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
r <- eqthr(s, NULL, g, crit = "use", target = c(a = 0.25, b = 0.5))
r$rule
#>   group target cut q
#> 1     a   0.25 0.7 0
#> 2     b   0.50 0.4 0
r$p
#> [1] 1 0 0 0 1 1 0 0
set.seed(1)
g <- rep(c("a", "b"), each = 200)
y <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.2))
s <- plogis(-1 + 2 * y + rnorm(400))
eqthr(s, y, g, crit = "fpr", target = 0.1)
#> Cuts by group for a stated fpr
#>  group target    cut   q
#>      a    0.1 0.5407 0.7
#>      b    0.1 0.5700 0.3
#> By group under these cuts:
#>  group   n  base    use    tpr fpr    fnr    ppv    npv   fpfn  fnn    acc
#>      a 200 0.415 0.4035 0.8313 0.1 0.1687 0.8550 0.8826 0.8357 0.07 0.8715
#>      b 200 0.185 0.2165 0.7297 0.1 0.2703 0.6236 0.9362 1.6300 0.05 0.8685
#> Under the common cut 0.5:
#>  group   n  base   use    tpr    fpr    fnr    ppv    npv  fpfn   fnn   acc
#>      a 200 0.415 0.440 0.8554 0.1453 0.1446 0.8068 0.8929 1.417 0.060 0.855
#>      b 200 0.185 0.295 0.8649 0.1656 0.1351 0.5424 0.9645 5.400 0.025 0.840
#> Cost per case (constrained, unconstrained, price):
#>   con  unc price
#>  0.13 0.12  0.01
eqthr(s, y, g, crit = "odds")$cost
#>         con  unc      price
#> 1 0.1421655 0.12 0.02216548
```

## The accuracy and fairness trade-off of cut-offs by group

[`fairfr()`](https://rootcoder007.github.io/crimlab/reference/fairfr.md):
For each tolerated gap d between groups in a chosen rate (false positive
rate, true positive rate or share flagged), the least expected cost per
case, and the best accuracy, that rules with one cut per group (and a
probability at the cut) can reach on the cases given, with the rules
that reach it. The curve gives in numbers the trade-off Berk (2019,
secs. 6.4 and 7.3) describes: what a stated degree of equality costs in
errors, from d = 0 (equal rates) to the unconstrained rules. It also
compares, with the same costs, the five policies of Barocas, Hardt and
Narayanan (2023, sec. 3, “Case study: Credit scoring”): each group’s own
best cut, a single cut, demographic parity, equal opportunity and
equalised odds.

``` r

set.seed(1)
g <- rep(c("a", "b"), each = 150)
y <- rbinom(300, 1, ifelse(g == "a", 0.4, 0.2))
s <- round(plogis(-1 + 2 * y + rnorm(300)), 2)
r <- fairfr(s, y, g, crit = "fpr")
r$front
#>          delta         gap      loss       acc   unc
#> 1  0.000000000 0.000000000 0.1247566 0.8752434 FALSE
#> 2  0.009635955 0.009635955 0.1214880 0.8785120 FALSE
#> 3  0.019271910 0.019271910 0.1190375 0.8809625 FALSE
#> 4  0.028907865 0.028907865 0.1170300 0.8829700 FALSE
#> 5  0.038543820 0.038543820 0.1163708 0.8836292 FALSE
#> 6  0.048179775 0.048179775 0.1134082 0.8865918 FALSE
#> 7  0.057815730 0.057815730 0.1113633 0.8886367 FALSE
#> 8  0.067451685 0.067451685 0.1100000 0.8900000 FALSE
#> 9  0.077087640 0.072359551 0.1100000 0.8900000 FALSE
#> 10 0.086723596 0.072359551 0.1100000 0.8900000 FALSE
#> 11 0.096359551 0.096359551 0.1100000 0.8900000  TRUE
plot(r$front$gap, r$front$acc, type = "b", xlab = "gap in fpr",
     ylab = "accuracy")
```

![](risk-tools_files/figure-html/fairfr-1.png)

## Integer risk scores

[`rskslm()`](https://rootcoder007.github.io/crimlab/reference/rskslm.md):
Fits a scoring system: small integer points for each predictor and an
integer intercept, at most `size` of the points non-zero, chosen to
minimise the mean logistic loss (the risk score problem of Ustun and
Rudin 2019, RiskSLIM, whose risks are plogis of the total) or the
weighted 0-1 loss (SLIM, Zeng, Ustun and Rudin 2017) plus a charge `c0`
for each non-zero point. Small problems are solved exactly by
enumerating every candidate; larger ones by a heuristic (rounding the
continuous relaxation, then discrete coordinate descent) returned with a
certified lower bound and the optimality gap, labelled as a heuristic.
Returns the points, the table from score to risk, the loss, the bound
and gap, training and cross-validated AUC and calibration error.

``` r

x <- cbind(a = c(1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0),
           b = c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1))
y <- c(1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1)
r <- rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01)
r$points
#> (Intercept)           a           b 
#>          -2           2           2
r$tab
#>   score n events obs      risk
#> 1    -2 3      0 0.0 0.1192029
#> 2     0 6      3 0.5 0.5000000
#> 3     2 3      3 1.0 0.8807971
rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01, loss = "01")$points
#> (Intercept)           a           b 
#>          -1           0           2
```

## The TRIPOD checklist for a risk tool

[`tripod()`](https://rootcoder007.github.io/crimlab/reference/tripod.md):
Lists the 37 items of the TRIPOD statement for reporting a multivariable
prediction model (Collins, Reitsma, Altman and Moons 2015) that apply to
a development study, a validation study or both, records where each is
reported, and lists those not yet reported. It is a bookkeeping aid for
a report on a risk tool (Fazel et al. 2016 follow it); it does not judge
whether an item is reported adequately.

``` r

r <- tripod(c("1" = "title", "10b" = "sec. 2.3", "16" = "Table 2"),
            type = "D")
r$miss
#>  [1] "2"   "3a"  "3b"  "4a"  "4b"  "5a"  "5b"  "5c"  "6a"  "6b"  "7a"  "7b"  "8"   "9"  
#> [15] "10a" "10d" "11"  "13a" "13b" "14a" "14b" "15a" "15b" "18"  "19b" "20"  "21"  "22"
```

## Do two scores flag the same cases?

[`flgcmp()`](https://rootcoder007.github.io/crimlab/reference/flgcmp.md):
Two risk scores can rank a population almost alike and still disagree
about who is in the top one per cent, which is where a detention or
supervision decision is made. For each top share,
[`flgcmp()`](https://rootcoder007.github.io/crimlab/reference/flgcmp.md)
forms the set each score flags, reports how far the two sets overlap,
and gives the observed outcome rate of the cases flagged by both, by the
first only, by the second only and by each score as a whole: the
comparison of boosted trees with a logistic regression in Kleinberg et
al. (2018, Table II). With further scores (`more`) it also measures
systemic failure across the K systems: the share of cases flagged by all
of them against the share independent systems with the same flag rates
would give, overall and by group, with a permutation test (algorithmic
monoculture: Kleinberg and Raghavan 2021; Barocas, Hardt and Narayanan
2023, ch. 8). It gives no intervals.

``` r

set.seed(3)
x <- matrix(rnorm(2000), 1000)
p <- plogis(-1 + x[, 1] + x[, 1] * x[, 2])
y <- rbinom(1000, 1, p)
flgcmp(p, plogis(-1 + x[, 1]), y, top = c(0.05, 0.25))
#> flgcmp: 1000 cases
#>   top  na  nb nab   ovl      both     aonly     bonly    a     b oboth oaonly obonly
#>  0.05  50  50  18 0.360 0.7777778 0.8125000 0.5312500 0.80 0.620    18     32     32
#>  0.25 250 250 172 0.688 0.6104651 0.5128205 0.2948718 0.58 0.512   172     78     78
```

## Proxy audit: how far the predictors stand in for a protected attribute

[`prxaud()`](https://rootcoder007.github.io/crimlab/reference/prxaud.md):
Leaving race out of a risk model does not keep it out of the predictions
when other predictors carry it (Berk and Hyatt 2015, V; Kleinberg et
al. 2018, V.A.2).
[`prxaud()`](https://rootcoder007.github.io/crimlab/reference/prxaud.md)
measures (a) how well the predictors recover the attribute, as the
cross-fitted area under the ROC curve of a model of `grp` on `x`, and
(b) what dropping each predictor, or each set of predictors, costs in
out-of-fold accuracy for `y` and changes in the gaps between the groups
at a cut. It reports the trade; it does not choose, and it does not say
whether a predictor may lawfully be used. With `nperm` it tests whether
the predictors recover the attribute better than chance: the adversarial
(information flow) test of Barocas, Hardt and Narayanan (2023, ch. 7),
by the permutation test of Ojala and Garriga (2010).

``` r

set.seed(4)
n <- 400
a <- rbinom(n, 1, 0.5)
x <- cbind(prior = rpois(n, 1 + a), age = rnorm(n, 30, 8),
           noise = rnorm(n))
y <- rbinom(n, 1, plogis(-1 + 0.5 * x[, "prior"] - 0.03 * x[, "age"]))
prxaud(x, y, a, lrn = "logit")
#> prxaud: 400 cases; the predictors recover `grp` with AUC 0.7428
#>   drop     brier       auc      gflag       gfpr        gfnr        dbrier        dauc
#>        0.1752183 0.6834001 0.26682692 0.23491124 -0.23200993  0.000000e+00  0.00000000
#>  prior 0.1878131 0.5597536 0.04807692 0.07573964  0.05459057  1.259478e-02 -0.12364648
#>    age 0.1768318 0.6458823 0.35817308 0.33136095 -0.35070306  1.613522e-03 -0.03751780
#>  noise 0.1751403 0.6859168 0.26121795 0.22544379 -0.23200993 -7.799724e-05  0.00251664
#>         dflag         dfpr       dfnr
#>   0.000000000  0.000000000  0.0000000
#>  -0.218750000 -0.159171598  0.2866005
#>   0.091346154  0.096449704 -0.1186931
#>  -0.005608974 -0.009467456  0.0000000
```

## Gelbach decomposition of a group coefficient

[`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md):
How much of the change in a group coefficient between a regression
without and with a set of covariates each block of covariates accounts
for (Gelbach 2016): the race coefficient of a detention or sentencing
regression “before and after controls”, split exactly among prior
record, charge, neighbourhood and any other blocks, in a way that does
not depend on the order in which the blocks enter.

``` r

set.seed(1)
n <- 400
g <- rep(c("a", "b"), each = n / 2)
pri <- rpois(n, ifelse(g == "b", 2, 1))
chg <- rnorm(n, ifelse(g == "b", 0.5, 0))
det <- 0.2 + 0.1 * pri + 0.2 * chg + 0.05 * (g == "b") + rnorm(n, 0, 0.3)
r <- gelbd(det, g, data.frame(pri, chg))
r$gap
#>   group      base    basese      full     fullse     diff         se        lo
#> 1     b 0.2540272 0.0395898 0.1021222 0.03526655 0.151905 0.02631108 0.1003362
#>          hi            p
#> 1 0.2034738 7.767656e-09
r$parts
#>   group block      delta         se         lo         hi            p     share
#> 1     b   pri 0.06787262 0.01475984 0.03894385 0.09680138 4.256169e-06 0.4468096
#> 2     b   chg 0.08403239 0.02250869 0.03991616 0.12814862 1.889647e-04 0.5531904
```

## Controlled and natural direct and indirect effects of a group

[`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md):
Splits the gap in an outcome between two groups (in detention, in
charging, in admission) into the part that runs through a mediator
(prior record, offence seriousness, the department applied to) and the
part that does not: the natural direct and indirect effects of Pearl
(2001), both ways round, their interaction, and the controlled direct
effect at fixed mediator values, by the mediation formula on cells or by
two linear regressions.

``` r

# Berkeley 1973, six largest departments (Barocas et al. 2023, Table 5.1)
app <- c(825, 520, 325, 417, 191, 373, 108, 25, 593, 375, 393, 341)
rate <- c(62, 60, 37, 33, 28, 6, 82, 68, 34, 35, 24, 7) / 100
sex <- rep(c("men", "women"), each = 6)
dep <- rep(LETTERS[1:6], 2)
r <- medpth(app * rate, sex, dep, n = app, ref = "men")
r$eff[1:6, ]
#>   group effect mval           est         se          lo          hi            p
#> 1 women     te <NA> -0.1331869173 0.01442035 -0.16145028 -0.10492356 2.557873e-20
#> 2 women   nde0 <NA>  0.0759260656 0.02397986  0.02892641  0.12292572 1.544215e-03
#> 3 women   nie1 <NA> -0.2091129829 0.02116486 -0.25059535 -0.16763062 5.073340e-23
#> 4 women   nde1 <NA>  0.0005449591 0.01589253 -0.03060382  0.03169374 9.726457e-01
#> 5 women   nie0 <NA> -0.1337318764 0.01053585 -0.15438176 -0.11308199 6.463429e-37
#> 6 women    int <NA> -0.0753811065 0.02221261 -0.11891702 -0.03184520 6.897578e-04
#>             pm
#> 1  1.000000000
#> 2 -0.570071499
#> 3  1.570071499
#> 4 -0.004091687
#> 5  1.004091687
#> 6  0.565979813
```

## Counterfactual fairness of a score under a linear causal model

[`cfair()`](https://rootcoder007.github.io/crimlab/reference/cfair.md):
Whether a score would have been different for each person had their
group been different, with every quantity the group affects moved
accordingly: counterfactual fairness (Kusner et al. 2017) under a stated
linear structural causal model with additive noise, and its
path-specific form (Chiappa 2019), in which only the paths through named
variables carry the change.

``` r

d <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
# the score does not read g, yet it is not counterfactually fair
r <- cfair(d, list(x = "g"), "g", c("(const)" = -2, x = 1),
           link = "logit")
r$rows
#>   group to      fact        cf       diff
#> 1     0  1 0.1824255 0.6224593 -0.4400338
#> 2     0  1 0.2689414 0.7310586 -0.4621172
#> 3     0  1 0.3775407 0.8175745 -0.4400338
#> 4     1  0 0.6224593 0.1824255  0.4400338
#> 5     1  0 0.7310586 0.2689414  0.4621172
#> 6     1  0 0.8175745 0.3775407  0.4400338
r$sum
#>   group n       mean   meanabs    maxabs share
#> 1   all 6  0.0000000 0.4473949 0.4621172     1
#> 2     0 3 -0.4473949 0.4473949 0.4621172     1
#> 3     1 3  0.4473949 0.4473949 0.4621172     1
```

## Search for a less discriminatory alternative among candidate models

[`ldasrc()`](https://rootcoder007.github.io/crimlab/reference/ldasrc.md):
Among candidate risk models scored on the same cases, those whose loss
is within `eps` of the best form a near-optimal set;
[`ldasrc()`](https://rootcoder007.github.io/crimlab/reference/ldasrc.md)
reports the member with the smallest disparity between groups (a less
discriminatory alternative, in the sense of disparate-impact law) and
how far the disparity ranges among models that predict equally well
(model multiplicity; Black, Raghavan and Barocas 2022).

``` r

y <- c(1, 1, 0, 0, 1, 0, 1, 0)
g <- rep(c("a", "b"), each = 4)
p <- cbind(m1 = c(1, 1, 1, 0, 1, 1, 1, 0), m2 = c(1, 1, 0, 0, 1, 1, 0, 0),
           m3 = c(1, 0, 0, 0, 1, 1, 1, 1))
ldasrc(p, y, g, eps = 0, loss = "err")
#> ldasrc: 3 models, 8 cases; best m1, alternative m1
#>  model  loss disp  near  best   alt
#>     m1 0.250  0.0  TRUE  TRUE  TRUE
#>     m2 0.250  0.5  TRUE FALSE FALSE
#>     m3 0.375  1.0 FALSE FALSE FALSE
```

## Recourse for a linear or points score

[`rcours()`](https://rootcoder007.github.io/crimlab/reference/rcours.md):
For each person a linear (or points) risk score flags, the least costly
change of the features they can act on that brings the score down to the
cut, within bounds and, for points scales, in whole steps (actionable
recourse, Ustun, Spangher and Liu 2019); and, by group, the share of
flagged people for whom no such change exists.

``` r

x <- rbind(c(prior = 4, prog = 0), c(prior = 1, prog = 0),
           c(prior = 6, prog = 0))
rcours(x, c(prior = 0.3, prog = -0.8), b = -1, act = "prog",
       hi = c(Inf, 2), grp = c("a", "a", "b"))
#> rcours: 3 people, 2 flagged, 0 without recourse
#>  group n nflag ninf shinf  cost
#>    all 3     2    0     0 0.625
#>      a 2     1    0     0 0.250
#>      b 1     1    0     0 1.000
```

## Roemer’s equality of opportunity

[`roemer()`](https://rootcoder007.github.io/crimlab/reference/roemer.md):
Compares the outcomes of people who exert the same degree of effort
relative to their type: types are groups defined by circumstances people
are not held responsible for, effort is measured by the quantile a
person occupies within their type, and inequality of opportunity at a
given effort quantile is the spread of the types’ outcomes there (Roemer
1998).

``` r

y <- c(10, 12, 15, 20, 5, 8, 9, 14)
ty <- rep(c("t1", "t2"), each = 4)
roemer(y, ty, probs = c(0.25, 0.5, 0.75, 1))
#> roemer: 2 types; iop 5.25, value 9
#>  prob t1 t2 range low
#>  0.25 10  5     5   5
#>  0.50 12  8     4   8
#>  0.75 15  9     6   9
#>  1.00 20 14     6  14
```

## Repair of features so that groups share one distribution

[`fdrep()`](https://rootcoder007.github.io/crimlab/reference/fdrep.md):
Moves each numeric feature, within each group, onto a common target
distribution (the median of the groups’ quantile functions) while
keeping each person’s rank within their group: the repair of Feldman et
al. (2015), full or partial, a pre-processing step that removes what a
feature says about group membership through its distribution.

``` r

x <- c(1, 2, 3, 4, 3, 4, 5, 6)
g <- rep(c("a", "b"), each = 4)
fdrep(x, g)$x
#> [1] 2 3 4 5 2 3 4 5
fdrep(x, g, lambda = 0.5)$x
#> [1] 1.5 2.5 3.5 4.5 2.5 3.5 4.5 5.5
```

## The Ladder leaderboard

[`ladrbd()`](https://rootcoder007.github.io/crimlab/reference/ladrbd.md):
Releases a submission’s holdout loss only when it beats the best loss
released so far by more than a margin, rounded to that margin, and
otherwise releases the previous best again (Blum and Hardt 2015): the
mechanism that keeps a leaderboard, or a team comparing many versions of
a risk tool on one holdout set, from overfitting the holdout.

``` r

ladrbd(c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
#> ladrbd: 6 submissions, eta 0.01, best released 0.2
#>  t  loss released   new
#>  1 0.300     0.30  TRUE
#>  2 0.290     0.30 FALSE
#>  3 0.295     0.30 FALSE
#>  4 0.250     0.25  TRUE
#>  5 0.249     0.25 FALSE
#>  6 0.200     0.20  TRUE
```

## Runaway feedback in predictive policing: the urn model

[`fbloop()`](https://rootcoder007.github.io/crimlab/reference/fbloop.md):
Simulates the feedback loop of Ensign et al. (2018): patrols are sent to
regions in proportion to the incidents discovered so far, and incidents
are discovered only where patrols go. Without correction the patrol
shares drift away from the regions’ true incident rates (and with
unequal rates run away to the highest); counting each discovery with the
inverse of the probability that the region was patrolled restores shares
proportional to the true rates.

``` r

a <- fbloop(c(north = 0.1, south = 0.1), days = 200, nrep = 50, seed = 1)
b <- fbloop(c(north = 0.1, south = 0.1), days = 200, nrep = 50, seed = 1,
            fix = TRUE)
rbind(urn = a$tab$sd, fixed = b$tab$sd)
#>            [,1]      [,2]
#> urn   0.2723218 0.2723218
#> fixed 0.2059830 0.2059830
```

## Generalised Pareto and extreme-value fits with return levels

[`gpdmle()`](https://rootcoder007.github.io/crimlab/reference/gpdmle.md):
Maximum likelihood fit of the generalised Pareto distribution (GPD) to
the excesses of a series over a threshold (peaks over threshold), or of
the generalised extreme-value distribution (GEV) to block maxima, with
standard errors and return levels: the extreme-value models used for
traffic conflicts (the shortest times to collision, as negated values),
the largest daily counts of calls or collisions, or response delays.

``` r

set.seed(3)
x <- rexp(500, 0.5)
gpdmle(x, u = 3, rp = c(100, 1000))
#> gpdmle: GPD fit to 105 values above u = 3 ; log-likelihood -165.515 
#>           est     se      lo       hi
#> sigma  2.1750 0.2847  1.6170  2.73296
#> xi    -0.2007 0.0894 -0.3759 -0.02545
#> return levels:
#>    rp    est     se    lo     hi
#>   100  7.955 0.3986 7.174  8.736
#>  1000 10.132 0.8463 8.473 11.790
gpdmle(apply(matrix(rnorm(3000), 100), 1, max), type = "gev", rp = 100)
#> gpdmle: GEV fit to 100 values  ; log-likelihood -66.001 
#>           est      se      lo       hi
#> mu     1.7792 0.04818  1.6847  1.87359
#> sigma  0.4423 0.03242  0.3787  0.50583
#> xi    -0.1611 0.05164 -0.2623 -0.05985
#> return levels:
#>   rp   est     se    lo    hi
#>  100 3.216 0.1429 2.936 3.496
```

``` r

res <- gpdmle(apply(matrix(rnorm(3000), 100), 1, max), type = "gev", rp = 100)
plot(res)
```

![](risk-tools_files/figure-html/gpdmle-plot-1.png)
