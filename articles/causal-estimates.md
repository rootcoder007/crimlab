# Causal estimates and regression discontinuity

Double machine learning, balance, sensitivity of an estimate to what was
not measured, and regression discontinuity.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Causal estimates

### Double machine learning by cross-fitting

[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md):
Estimates a causal parameter from orthogonal scores whose nuisance
functions (outcome regressions, propensities) are learned out of fold:
each fold’s predictions come from learners fitted on the other folds, so
that the estimate keeps root-n inference while the learners are flexible
(Chernozhukov et al. 2018). The learning, the scores, the estimate and
its standard error are all compiled; the folds are the caller’s, so
results can be matched with other software fold for fold.

``` r

set.seed(1)
n <- 500
x <- matrix(rnorm(n * 5), n)
d <- x[, 1] + rnorm(n)
y <- 0.5 * d + x[, 1] - x[, 2] + rnorm(n)
fold <- sample(rep(1:5, length.out = n))
r <- dmlx(y, d, x, "plr", fold, lrn = "glm", lrnd = "glm")
c(r$coef, r$se)
#> [1] 0.52843259 0.04737872
# the arm means from given nuisances, all rows one fold
dt <- rbinom(n, 1, plogis(x[, 1]))
yt <- dt + x[, 1] + rnorm(n)
pr <- cbind(g0 = x[, 1], g1 = 1 + x[, 1], m = plogis(x[, 1]))
a <- dmlx(yt, dt, model = "aipw", pred = pr, arm = TRUE)
a$arm
#>   term         est         se
#> 1  mu1  1.00871621 0.07455171
#> 2  mu0 -0.00171465 0.07586316
colMeans(a$score)
#>          g0          g1 
#> -0.00171465  1.00871621
# the result goes straight to the policy and heterogeneity functions
polval(pol = x[, 1] > 0, score = a)$est
#>    term       est         se        lo        hi  z  p
#> 1 value 0.4625039 0.08661767 0.2927364 0.6322715 NA NA
try(dmlx(yt, dt, model = "plr", pred = pr[, 1:2], arm = TRUE))
#> Error : dmlx: `arm` is for models "irm", "aipw" and "tmle".
```

### The U-learner of conditional average treatment effects

[`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md):
Estimates how the effect of a 0/1 treatment varies with the covariates
(Kunzel et al. 2019, sec. 2 and appendix): the outcome regression
`m(x) = E[y | x]` and the propensity `e(x) = P(d = 1 | x)` are learned
out of fold, as in
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
each fold predicted by learners fitted on the others; the pseudo-outcome
`u = (y - m) / (d - e)` has expectation `tau(x)` given `x` when the
treatment is unconfounded given `x`; and `tau` is the learner `lrnt`
fitted to `u` on all the rows. The mean of `tau` over the rows is
reported as `ate`.

``` r

set.seed(6)
n <- 400
x <- matrix(rnorm(n * 2), n)
d <- rbinom(n, 1, plogis(0.5 * x[, 1]))
y <- x[, 2] + d * (1 + x[, 1]) + rnorm(n)
fold <- sample(rep(1:4, length.out = n))
r <- ulcate(y, d, x, fold, lrn = "glm", lrnd = "glm")
r
#> ulcate: U-learner of the effect of d, 400 rows; mean effect 0.9368
#> tau from -2.416 to 3.844
```

### Design-based causal effects of a 0/1 treatment

[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md):
The battery of estimators of the effect of a 0/1 treatment `d` on an
outcome `y` given covariates `x` that do not learn the nuisances by
cross-fitting: Hajek-normalised inverse probability weighting,
g-computation, subclassification on the propensity, nearest-neighbour
matching on the propensity with a caliper, and entropy balancing,
covariate-balancing weights for the effect on the treated.
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
gives the cross-fitted ones (augmented inverse probability weighting,
targeted maximum likelihood, the interactive model).

``` r

set.seed(1)
x <- matrix(rnorm(400), 200)
d <- rbinom(200, 1, plogis(x[, 1]))
y <- 2 * d + x[, 1] - x[, 2] + rnorm(200)
cbatt(y, d, x, reps = 99, seed = 1)$res
#>        est        se       lo      hi med n1  n0
#> 1 2.077253 0.1680322 1.747917 2.40659  NA 99 101
cbatt(y, d, x, est = "ebal", tgt = "att", reps = 99, seed = 1)$res
#>        est        se       lo       hi med n1  n0
#> 1 2.067763 0.1830696 1.708953 2.426573  NA 99 101
cbatt(y, d, x, est = "psm", tgt = "att", calip = 0.2)$res
#>        est        se       lo       hi      med n1  n0
#> 1 2.011912 0.2508233 1.520307 2.503517 2.228522 99 101
# given scores: Horvitz-Thompson with the influence-function error, and
# matching with replacement on the logit
e <- plogis(x[, 1])
cbatt(y, d, ps = e, norm = FALSE, se = "if")$res
#>        est        se       lo       hi med n1  n0
#> 1 2.044591 0.2857868 1.484459 2.604722  NA 99 101
cbatt(y, d, ps = e, est = "psm", tgt = "att", repl = TRUE,
      calsc = "logit", calip = 0.2)$res
#>        est       se       lo       hi     med n1  n0
#> 1 2.000993 0.254055 1.503054 2.498931 1.77645 99 101
try(cbatt(y, d, ps = e, est = "gcomp"))
#> Error : cbatt: `x` must give the covariates ("ipw", "sub" and "psm" do without them given `ps` or `w`).
```

### Covariate balance and overlap

[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md):
The standardised mean difference and variance ratio of each covariate
between the treated and the controls, before and after weighting, with a
verdict by a threshold; and the overlap of the propensity between the
arms.

``` r

set.seed(1)
x <- data.frame(age = rnorm(200, 40, 10), prior = rpois(200, 2))
d <- rbinom(200, 1, plogis((x$age - 40) / 10))
smdbal(x, d)
#> smdbal: balanced at 0.1: FALSE; overlap: FALSE
#>    var        m1        m0         smd        vr
#>    age 44.748673 36.687615  0.95167893 1.4812747
#>  prior  2.010989  2.119266 -0.07443683 0.7480863
#>        min1      max1       min0      max0  out     wmax
#>  0.07702527 0.9358613 0.04919905 0.7742637 0.09 12.98275
w <- cbatt(rnorm(200), d, x, est = "ebal", tgt = "att", reps = 0)$w
smdbal(x, d, w = w)$tab
#>     var        m1        m0         smd        vr       m1w       m0w          smdw
#> 1   age 44.748673 36.687615  0.95167893 1.4812747 44.748673 44.748673 -8.388583e-16
#> 2 prior  2.010989  2.119266 -0.07443683 0.7480863  2.010989  2.010989 -3.052964e-16
#>         vrw
#> 1 1.9940894
#> 2 0.6845163
```

### E-values: how strong an unmeasured confounder must be

[`evlx()`](https://rootcoder007.github.io/crimlab/reference/evlx.md):
The E-value of VanderWeele and Ding (2017): the smallest strength of
association, on the risk-ratio scale, that an unmeasured confounder
would need with both the treatment and the outcome to explain away an
estimate; and that of the confidence limit nearer the null.

``` r

evlx(3.9, 1.8, 8.7)
#>       rr   evalue    evlim 
#> 3.900000 7.263034 3.000000
evlx(0.8, 0.71, 0.91, type = "hr")
#>        rr    evalue     evlim 
#> 0.8567726 1.6088913 1.3360826
evlx(0.5, type = "smd", sd = 0.1)
#>       rr   evalue    evlim 
#> 1.576173 2.529142 1.968037
# how strong a confounder must be to move a ratio of 3.9 down to 2
evlx(3.9, 1.8, 8.7, true = 2)
#>       rr   evalue    evlim 
#> 3.900000 3.311066 1.000000
```

### Rosenbaum sensitivity bounds for matched pairs

[`rswp()`](https://rootcoder007.github.io/crimlab/reference/rswp.md),
[`rshl()`](https://rootcoder007.github.io/crimlab/reference/rswp.md):
How strong would hidden bias have to be to explain away a matched-pairs
result? `gam` is Gamma, the most the odds of treatment can differ within
a pair because of an unobserved covariate (1: no hidden bias).
[`rswp()`](https://rootcoder007.github.io/crimlab/reference/rswp.md)
gives the bounds on the one-sided p-value of Wilcoxon’s signed-rank test
at each Gamma (Rosenbaum 1987), from the normal approximation, and the
Gamma at which the upper bound reaches `alpha`.
[`rshl()`](https://rootcoder007.github.io/crimlab/reference/rswp.md)
gives the bounds on the Hodges-Lehmann estimate of the effect (Rosenbaum
1993), computed exactly from the Walsh averages, with no grid.

``` r

set.seed(1)
d <- rnorm(50, 0.5)
rswp(d, gam = c(1, 1.5, 2))
#> $p
#>   gam          plo          pup
#> 1 1.0 7.807040e-06 7.807040e-06
#> 2 1.5 7.347225e-09 8.087079e-04
#> 3 2.0 7.012883e-12 8.061278e-03
#> 
#> $gcrit
#> [1] 2.741017
#> 
#> $t
#> [1] 1085
rshl(d, gam = c(1, 1.5, 2))
#>   gam        lo        hi
#> 1 1.0 0.6526343 0.6526343
#> 2 1.5 0.4985346 0.7876529
#> 3 2.0 0.3952356 0.8803900
```

### Colliders of a directed acyclic graph

[`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md):
[`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md)
lists the colliders of a causal graph: every pair of causes
`a -> c <- b` of a common effect `c`. Conditioning on a collider (or on
a consequence of it), as a study of arrestees or of convicted people
does, opens a path between its causes and makes them associated when
they are not (Hernan and Robins 2020, ch. 8; see
[`colarr()`](https://rootcoder007.github.io/crimlab/reference/colarr.md)).
A collider whose causes are not adjacent is unshielded, a v-structure:
the v-structures and the skeleton of a graph are what the data can tell
apart (Verma and Pearl 1990).

``` r

# offending and mental illness both raise the chance of arrest; a study
# of arrestees conditions on the collider "arrest"
g <- dagcol(c("offend", "mental", "policing", "arrest"),
            c("arrest", "arrest", "arrest", "record"))
g
#> dagcol: 3 colliders among 5 nodes, 3 unshielded (v-structures)
#>       a      c        b shielded
#>  offend arrest   mental    FALSE
#>  offend arrest policing    FALSE
#>  mental arrest policing    FALSE
dagcol(c("a", "b", "a"), c("c", "c", "b"), triple = c("a", "c", "b"))$query
#> collider shielded 
#>     TRUE     TRUE
# the effect of Z on Y with A -> Z, A -> Y, R -> Z, R -> Y
g <- dagcol(c("A", "A", "Z", "R", "R"), c("Z", "Y", "Y", "Z", "Y"),
            x = "Z", y = "Y", adj = "A", find = TRUE)
g$open
#> [1] "Z <- R -> Y"
g$sets
#> [[1]]
#> [1] "A" "R"
```

### Generalisability weights for a trial

[`gensw()`](https://rootcoder007.github.io/crimlab/reference/gensw.md):
The weights that make the units of a randomised trial stand for a target
population, and how far the trial is from it. The data hold the trial’s
units (`s = 1`) and a sample of the target (`s = 0`) with the same
covariates. The sampling score `ps`, the chance of being in the trial
given the covariates, is a logistic regression of `s` on `x`, trimmed to
\[trim, 1 - trim\].

``` r

set.seed(8)
n <- 600
d <- data.frame(age = rnorm(n, 35, 10), prior = rpois(n, 1.5))
d$s <- rbinom(n, 1, plogis(-1 + 0.04 * (d$age - 35) + 0.3 * d$prior))
g <- gensw(d, "s", c("age", "prior"), target = "transport")
g
#> gensw: 223 trial units to transport to 377; logit SMD 0.47, Tipton's index 0.96, effective size 183.7
#>    var target  trial wtrial    smd      wsmd
#>    age 33.012 36.075 32.979 0.3000 -0.003267
#>  prior  1.358  1.771  1.317 0.3693 -0.036677
g$bal
#>     var   target    trial    wtrial       smd         wsmd
#> 1   age 33.01239 36.07538 32.979032 0.2999789 -0.003266946
#> 2 prior  1.35809  1.77130  1.317055 0.3693281 -0.036677349
```

### Transport a trial’s effect to a target population

[`trnsp()`](https://rootcoder007.github.io/crimlab/reference/trnsp.md):
The average treatment effect of a randomised trial carried over to a
target population whose covariates differ from the trial’s, by the
outcome model and by inverse odds weighting (Dahabreh et al. 2020;
Westreich et al. 2017). The data hold the trial’s units (`s = 1`), with
outcome and treatment, and a sample of the target (`s = 0`), with the
covariates only; `y` and `d` are not read outside the trial and may be
`NA` there.

``` r

set.seed(9)
n <- 600
d <- data.frame(age = rnorm(n, 35, 10))
d$s <- rbinom(n, 1, plogis(-0.05 * (d$age - 35)))
d$t <- ifelse(d$s == 1, rbinom(n, 1, 0.5), NA)
d$y <- ifelse(d$s == 1, 0.5 * d$t + 0.02 * d$t * d$age + rnorm(n), NA)
trnsp(d, "y", "t", "s", "age", nboot = 100, seed = 1)
#> trnsp: the trial's effect transported to the rows outside it, 100 bootstrap draws (0 failed)
#>  method   est     se     lo    hi
#>      om 1.182 0.1282 0.9308 1.433
#>     iow 1.197 0.1288 0.9442 1.449
```

### Targeted maximum likelihood for a randomised trial

[`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md):
The average treatment effect of a randomised trial with adjustment for
baseline covariates by targeted maximum likelihood (Moore and van der
Laan 2009): more precise than the difference in means when the
covariates predict the outcome, and consistent whatever the outcome
model, since the chance of treatment is known by design.

``` r

set.seed(10)
n <- 300
d <- data.frame(prior = rpois(n, 2), age = runif(n, 18, 50),
                t = rbinom(n, 1, 0.5))
d$days <- 30 - 6 * d$t + 3 * d$prior - 0.1 * d$age + rnorm(n, sd = 4)
rcttml(d, "days", "t", c("prior", "age"))
#> rcttml: gaussian outcome, 300 participants; targeted maximum likelihood, g-computation and the difference in means
#>  method    est     se     lo     hi         p
#>    tmle -6.454 0.4857 -7.406 -5.502 2.775e-40
#>   gcomp -6.454     NA     NA     NA        NA
#>   unadj -6.760 0.6640 -8.061 -5.459 2.424e-24
d$rearrest <- rbinom(n, 1, plogis(-1 - 0.6 * d$t + 0.4 * d$prior))
rcttml(d, "rearrest", "t", "prior", fam = "binomial")$tab
#>   method        est         se         lo          hi           p
#> 1   tmle -0.1443982 0.05330437 -0.2488729 -0.03992356 0.006749907
#> 2  gcomp -0.1443982         NA         NA          NA          NA
#> 3  unadj -0.1570057 0.05574479 -0.2662635 -0.04774791 0.004854871
# standard errors for the g-computation row
rcttml(d, "days", "t", c("prior", "age"), inter = TRUE, se = "hc2")$tab
#>   method       est        se        lo        hi            p
#> 1   tmle -6.453086 0.4857370 -7.405113 -5.501059 2.823152e-40
#> 2  gcomp -6.453086 0.4880016 -7.409551 -5.496620 6.421167e-40
#> 3  unadj -6.759998 0.6640163 -8.061446 -5.458550 2.423856e-24
rcttml(d, "rearrest", "t", "prior", fam = "binomial", se = "if")$tab
#>   method        est         se         lo          hi           p
#> 1   tmle -0.1443982 0.05330437 -0.2488729 -0.03992356 0.006749907
#> 2  gcomp -0.1443982 0.05321546 -0.2486986 -0.04009783 0.006658388
#> 3  unadj -0.1570057 0.05574479 -0.2662635 -0.04774791 0.004854871
try(rcttml(d, "rearrest", "t", "prior", fam = "binomial", se = "hc2"))
#> Error : rcttml: `se = "hc2"` is for `fam = "gaussian"`.
```

### Horvitz-Thompson and Hajek weighting estimators side by side

[`hjkipw()`](https://rootcoder007.github.io/crimlab/reference/hjkipw.md):
The inverse-probability-weighted means of the two arms and the effect of
a 0/1 treatment, from propensity scores (or weights) the user supplies,
by the two weighting estimators at once: Horvitz-Thompson, each weighted
sum divided by the number of units, and Hajek, each divided by the sum
of its weights, with standard errors from the influence function.
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(`est = "ipw"`) gives either estimate on its own, with the same numbers
from the same `ps`: Hajek by default, Horvitz-Thompson with
`norm = FALSE`, and this standard error with `se = "if"` (a bootstrap
one by default); it also fits the scores from covariates when `ps` is
not given. This function gives both estimates and the two arm means side
by side from given scores.

``` r

set.seed(3)
n <- 400
x <- rnorm(n)
ps <- plogis(0.5 * x)
d <- rbinom(n, 1, ps)
y <- 1 + 2 * d + x + rnorm(n)
hjkipw(y, d, ps)
#>   method term       est         se        lo       hi
#> 1     ht  mu1 2.9469782 0.16715763 2.6193552 3.274601
#> 2     ht  mu0 0.9837217 0.12699652 0.7348131 1.232630
#> 3     ht  ate 1.9632565 0.24200170 1.4889419 2.437571
#> 4  hajek  mu1 3.0734573 0.09715096 2.8830449 3.263870
#> 5  hajek  mu0 0.9588787 0.10518620 0.7527176 1.165040
#> 6  hajek  ate 2.1145785 0.14318675 1.8339377 2.395219
hjkipw(y, d, ps, tgt = "att")
#>   method term      est         se        lo       hi
#> 1     ht  mu1 3.305273 0.09747485 3.1142254 3.496320
#> 2     ht  mu0 1.234134 0.19559083 0.8507833 1.617485
#> 3     ht  att 2.071138 0.21853403 1.6428195 2.499457
#> 4  hajek  mu1 3.305273 0.09747485 3.1142254 3.496320
#> 5  hajek  mu0 1.171551 0.11934665 0.9376358 1.405466
#> 6  hajek  att 2.133722 0.15409403 1.8317029 2.435740
# the same from the weights
hjkipw(y, d, w = cipw(d, ps))[1:3, ]
#>   method term       est        se        lo       hi
#> 1     ht  mu1 2.9469782 0.1671576 2.6193552 3.274601
#> 2     ht  mu0 0.9837217 0.1269965 0.7348131 1.232630
#> 3     ht  ate 1.9632565 0.2420017 1.4889419 2.437571
try(hjkipw(y, d))
#> Error : hjkipw: give `ps` or `w`, one of the two.
```

### Augmented inverse probability weighting without cross-fitting

[`aipwx()`](https://rootcoder007.github.io/crimlab/reference/aipwx.md):
The doubly robust estimate of the average effect of a 0/1 treatment: the
outcome models’ predicted difference, corrected by the weighted
residuals, consistent when either the propensity scores or the two
outcome models are right (Robins, Rotnitzky and Zhao 1994; Bang and
Robins 2005; Glynn and Quinn 2010). The scores and the predictions are
the user’s, or are fitted here on the whole sample from covariates `x`.
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
(`model = "aipw"`) computes the same score from nuisances learned out of
fold (cross-fitting) by flexible learners, and with the predictions
given (`pred`, `fold = NULL`, `arm = TRUE`) the same estimates and
standard errors as here; this function also fits the parametric
nuisances (a logistic and a linear model) itself. Prefer cross-fitting
when the nuisances are learned by machine learning or with many
covariates, where fitting and evaluating on the same units biases the
estimate.

``` r

set.seed(4)
n <- 500
x <- cbind(age = rnorm(n), prior = rpois(n, 2))
d <- rbinom(n, 1, plogis(0.4 * x[, 1]))
y <- 1 + 1.5 * d + x[, 1] + 0.3 * x[, 2] + rnorm(n)
aipwx(y, d, x = x)$tab
#>   term      est         se       lo       hi
#> 1  mu1 3.064276 0.07917879 2.909089 3.219464
#> 2  mu0 1.555112 0.08187373 1.394642 1.715581
#> 3  ate 1.509164 0.09074738 1.331303 1.687026
# a binary outcome
r <- rbinom(n, 1, plogis(-1 + 0.8 * d + 0.5 * x[, 1]))
aipwx(r, d, x = x, fam = "binomial")$tab
#>   term       est         se        lo        hi
#> 1  mu1 0.4692189 0.03129242 0.4078868 0.5305509
#> 2  mu0 0.2660526 0.02941836 0.2083936 0.3237115
#> 3  ate 0.2031663 0.04262794 0.1196171 0.2867155
try(aipwx(y, d))
#> Error : aipwx: `x` is needed to fit `ps`.
```

### Propensity-score matching with replacement

[`psmtch()`](https://rootcoder007.github.io/crimlab/reference/psmtch.md):
Each treated unit is matched to the `k` controls nearest to it on the
logit of the propensity score, with replacement (a control may serve
several treated units), within an optional caliper, and the effect on
the treated is estimated with the standard error of Abadie and Imbens
(2006), which accounts for the controls used more than once.
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(`est = "psm"`) matches greedily without replacement on the score by
default; with tgt = “att”, repl = TRUE, calsc = “logit” (and the same
`k`) it gives this estimate and standard error, without the `pairs`
table and the weights returned here. Check the balance of the matched
sample with
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
and the weights `w`.

``` r

set.seed(5)
n <- 300
x <- rnorm(n)
ps <- plogis(-0.8 + 0.7 * x)
d <- rbinom(n, 1, ps)
y <- 2 * d + x + rnorm(n)
m <- psmtch(d, ps, y, k = 2, calip = 0.2)
m$res
#>        est        se       lo       hi  n1  n0 nun
#> 1 1.960958 0.1606723 1.646046 2.275869 109 109   1
head(m$pairs)
#>   treated control        dist
#> 1       1     286 0.006479218
#> 2       1     258 0.007898400
#> 3       2     287 0.010918546
#> 4       2     218 0.024096594
#> 5       4     265 0.003263459
#> 6       4     294 0.007285048
smdbal(data.frame(x = x), d, w = m$w)$tab
#>   var        m1         m0       smd      vr       m1w       m0w         smdw       vrw
#> 1   x 0.3683812 -0.1886809 0.5879697 1.02887 0.3958099 0.3987277 -0.003079698 0.9928768
try(psmtch(d, ps, y, k = 0))
#> Error : psmtch: `k` must be one whole number from 1 to the controls, 190.
```

### Sensitivity of a mean to outcomes missing not at random

[`mnarsn()`](https://rootcoder007.github.io/crimlab/reference/mnarsn.md):
How far the outcomes that are missing would have to differ from those
observed before the conclusion about a mean, or about the difference in
means between two arms, changes. A follow-up that loses the people who
reoffended, or a survey that loses the victims who were hurt worst, is
missing not at random: the observed mean is then biased, and no test on
the observed data can tell by how much. The analysis here assumes a
difference and shows what it does.

``` r

# days to rearrest in two arms, some lost to follow-up
y <- c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA,
       30, 35, 41, NA, 28, 33, NA, 39, 36, 31)
d <- rep(c(1, 0), each = 10)
r <- mnarsn(y, d)
r$tab
#>        delta      est       se        lo       hi
#> 1 -12.244338 13.77313 5.022813  3.928595 23.61766
#> 2  -9.183253 14.69145 4.883772  5.119436 24.26347
#> 3  -6.122169 15.60978 4.781982  6.237266 24.98229
#> 4  -3.061084 16.52810 4.719854  7.277359 25.77885
#> 5   0.000000 17.44643 4.698963  8.236631 26.65623
#> 6   3.061084 18.36475 4.719854  9.114009 27.61550
#> 7   6.122169 19.28308 4.781982  9.910567 28.65559
#> 8   9.183253 20.20140 4.883772 10.629388 29.77342
#> 9  12.244338 21.11973 5.022813 11.275197 30.96426
r$tip
#>      down        up 
#> -21.38191        NA
# the shift of both arms at which the difference loses significance
mnarsn(y, d, delta = c(-10, 0, 10), arm = "both")$tip
#>      down        up 
#> -29.64454  56.05172
# a reoffence, 0 or 1: the worst-case bounds as well
mnarsn(c(1, 0, 0, NA, 1, NA, 0, 0), lim = c(0, 1))$bounds
#> lower upper 
#>  0.25  0.50
try(mnarsn(c(1, NA, NA)))
#> Error : mnarsn: `y` needs two observed values at least.
```

### Value of a treatment policy

[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md):
Estimates the mean outcome a treatment policy would give, and the
difference between the values of two policies: by sample means in a
randomised trial, or by doubly robust (augmented inverse-probability
weighted, AIPW) scores from the outcome regressions and the propensity
(Athey and Wager 2021). A policy gives each row a probability of
treatment (0 or 1 for a rule, a share for a lottery); with a score
matrix of more than two columns it gives each row one of several
actions.

``` r

set.seed(1)
n <- 400
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- (x - 0.5) * d + rnorm(n, sd = 0.2)
polval(y, d, pol = x > 0.5, pol2 = 0.5)
#> polval: value of a policy by sample means, 400 rows
#>    term      est      se       lo       hi     z         p
#>   value  0.10473 0.01680  0.07180 0.137666    NA        NA
#>  value2 -0.01575 0.01177 -0.03881 0.007313    NA        NA
#>    diff  0.12048 0.01177  0.09742 0.143544 10.24 1.328e-24
polval(y, d, pol = x > 0.5, m1 = x - 0.5, m0 = 0, ps = 0.5)
#> polval: value of a policy by doubly robust scores, 400 rows
#>   term    est      se      lo     hi
#>  value 0.1028 0.01671 0.07005 0.1355
```

### Policy tree

[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md):
Finds the shallow decision tree (depth 1 or 2) that assigns each row one
of two or more actions so as to maximise the sum of the doubly robust
(AIPW) scores of the assigned actions (Athey and Wager 2021; Zhou, Athey
and Wager 2023), by exhaustive search over the splits, as ‘policytree’
does. Costs are subtracted from the scores first.

``` r

set.seed(6)
n <- 300
x <- matrix(runif(n * 3), n, dimnames = list(NULL, c("a", "b", "c")))
d <- rbinom(n, 1, 0.5)
y <- (x[, 2] - 0.5) * d + rnorm(n, sd = 0.1)
tr <- seq_len(n) <= 200
f <- poltr(x[tr, ], y[tr], d[tr], m1 = 0, m0 = 0, ps = 0.5, depth = 1)
f
#> poltr: policy tree of depth 1, 200 rows; value 0.1071
#> b <= 0.3950697
#>   action 1 (73 rows)
#> b > 0.3950697
#>   action 2 (127 rows)
polval(y[!tr], d[!tr], pol = predict(f, x[!tr, ]) == 2)
#> polval: value of a policy by sample means, 100 rows
#>   term     est      se      lo     hi
#>  value 0.08936 0.02267 0.04493 0.1338
```

### Budget and cost curves of a treatment rule

[`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md):
Traces what a rule that treats rows in order of a priority gains as more
rows are treated or more money is spent: the cumulative gain (the sum of
the doubly robust effect scores of the rows treated, per row of the
data) against the share treated and against the cumulative cost, with
half-sample bootstrap bands, and the area between the normalised cost
curve and the diagonal (Sun, Du and Wager 2021; Golub Capital Social
Impact Lab 2023, sec. 6.5). When costs differ between rows, ranking by
predicted effect per unit of predicted cost spends a budget best: pass
that ratio as `pri`.

``` r

set.seed(7)
n <- 500
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
cost <- 1 + 3 * (x > 0.7)
r <- cstcrv(pri = 2 * x / cost, y, d, m1 = 1, m0 = 0, ps = 0.5,
            cost = cost, nboot = 50)
r
#> cstcrv: gain and cost of treating by priority, 500 rows, 50 half-sample replicates
#>    q  cost     cse   gain      se      lo     hi
#>  0.1 0.100 0.00000 0.1051 0.02609 0.05401 0.1563
#>  0.2 0.200 0.00000 0.1784 0.03261 0.11450 0.2423
#>  0.3 0.300 0.00000 0.2841 0.05067 0.18477 0.3834
#>  0.4 0.400 0.00000 0.3431 0.04916 0.24680 0.4395
#>  0.5 0.584 0.04682 0.4481 0.06131 0.32791 0.5682
#>  0.6 0.960 0.05649 0.5668 0.07673 0.41637 0.7171
#>  0.7 1.312 0.05824 0.6965 0.07900 0.54167 0.8513
#>  0.8 1.610 0.05570 0.8065 0.09483 0.62068 0.9924
#>  0.9 1.836 0.05410 0.8835 0.10312 0.68138 1.0856
#>  1.0 1.936 0.05410 0.8967 0.10497 0.69099 1.1025
#>  term    est      se      lo     hi     z        p
#>  area 0.1157 0.03492 0.04721 0.1841 3.312 0.000927
plot(r)
```

![](causal-estimates_files/figure-html/cstcrv-1.png)

### Rank-weighted average treatment effects: TOC, AUTOC and Qini

[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md):
Measures how well a prioritisation rule ranks the rows by their
treatment effect (Yadlowsky et al. 2025): the targeting operator
characteristic (TOC) curve gives the average effect among the top share
of rows by priority less the average effect of all; its area (AUTOC) and
its area weighted by the share (the Qini coefficient) are rank-weighted
average treatment effects (RATE). Effects come from doubly robust (AIPW)
scores, standard errors from half-sample bootstraps. A RATE above 0 says
the rule ranks rows with larger effects first; a RATE of 0 that it does
no better than chance.

``` r

set.seed(5)
n <- 500
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
r <- ratetc(pri = x, y, d, m1 = 1, m0 = 0, ps = 0.5, nboot = 50)
r
#> ratetc: rank-weighted average treatment effects, 500 rows, 50 half-sample replicates
#>   term    est      se     lo     hi     z         p
#>  autoc 0.3887 0.09973 0.1932 0.5842 3.897 9.721e-05
#>   qini 0.1694 0.03340 0.1039 0.2349 5.071 3.960e-07
plot(r)
```

![](causal-estimates_files/figure-html/ratetc-1.png)

### Average treatment effects by ranked predicted effect

[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md):
Sorts the rows into `q` groups by their predicted treatment effect
(quintiles by default), within each fold of the cross-fitting, and
estimates the average treatment effect of each group by the mean of the
doubly robust (AIPW) scores of its rows, with the differences from the
first group, their tests and Romano-Wolf adjusted p-values from
[`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md)
(Chernozhukov et al. 2025; Golub Capital Social Impact Lab 2023,
sec. 4.2.2.1). Rising group effects are evidence that the predicted
effects sort the rows by their true effects.

``` r

set.seed(3)
n <- 600
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
fold <- rep(1:3, length.out = n)
tau <- 2 * x + rnorm(n, sd = 0.3)  # stands for an out-of-fold fit
r <- cateq(tau, fold, y, d, m1 = 1, m0 = 0, ps = 0.5, nrep = 500)
r
#> cateq: average treatment effects in 5 groups ranked by predicted effect, 600 rows
#>  group   n    tau    est     se      lo     hi
#>      1 120 0.1478 0.3089 0.1926 -0.0685 0.6863
#>      2 120 0.5994 0.6757 0.2070  0.2700 1.0814
#>      3 120 0.9891 0.9553 0.1987  0.5659 1.3447
#>      4 120 1.4300 1.1117 0.1805  0.7579 1.4654
#>      5 120 1.9275 1.8553 0.1762  1.5099 2.2007
#> differences from group 1:
#>  group    est     se     z         p  padj
#>      2 0.3668 0.2827 1.297 1.945e-01 0.206
#>      3 0.6464 0.2767 2.336 1.948e-02 0.038
#>      4 0.8027 0.2639 3.042 2.354e-03 0.010
#>      5 1.5464 0.2610 5.924 3.145e-09 0.000
plot(r)
```

![](causal-estimates_files/figure-html/cateq-1.png)

### Calibration test of predicted treatment effects

[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md):
Tests whether predicted treatment effects are right on average and
whether they detect heterogeneity, by the best linear predictor
regression of Chernozhukov et al. (2025) in the form of the
`test_calibration()` of ‘grf’: the outcome residual is regressed on the
mean prediction and on the deviation of each row’s prediction from the
mean, both multiplied by the treatment residual. A coefficient of 1 on
the first says the mean prediction is right; a coefficient of 1 on the
second says the predictions vary as the true effects do, and a
coefficient significantly above 0 that there is heterogeneity the
predictions capture.

``` r

set.seed(4)
n <- 500
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- x + d * 2 * x + rnorm(n)
tau <- 2 * x + rnorm(n, sd = 0.2)  # stands for an out-of-fold fit
catcal(y, d, tau, m = 2 * x, ps = 0.5)
#> catcal: calibration of predicted effects, 500 rows; one-sided p-values, HC3
#>  term    est      se      t         p     lo    hi
#>  mean 0.9785 0.08853 11.054 7.490e-26 0.8046 1.152
#>   dif 0.9990 0.13225  7.554 1.021e-13 0.7391 1.259
```

### Best linear projection of the conditional average treatment effect

[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md):
Summarises how the effect of a 0/1 treatment varies with chosen
covariates by the least-squares regression of the doubly robust (AIPW)
effect scores on them (Semenova and Chernozhukov 2021), with
heteroskedasticity-robust (HC3) standard errors: the
`best_linear_projection()` of ‘grf’.

``` r

set.seed(2)
n <- 500
x <- matrix(rnorm(n * 2), n, dimnames = list(NULL, c("age", "prior")))
d <- rbinom(n, 1, 0.5)
y <- x[, 2] + d * (1 + 0.5 * x[, 1]) + rnorm(n)
blproj(x, y, d, m1 = x[, 2] + 1 + 0.5 * x[, 1], m0 = x[, 2], ps = 0.5)
#> blproj: best linear projection of the effect, 500 rows, HC3 standard errors
#>         term      est      se      t         p      lo     hi
#>  (Intercept)  0.98196 0.08945 10.978 2.979e-25  0.8062 1.1577
#>          age  0.54546 0.08800  6.198 1.200e-09  0.3726 0.7184
#>        prior -0.06493 0.09120 -0.712 4.768e-01 -0.2441 0.1143
```

### Causal forest with cross-fitted effects

[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md):
Estimates the conditional average treatment effect tau(x) of a 0/1
treatment at every row, out of fold, with a variance for each, by an
honest causal forest grown on residualised outcomes and treatments (the
R-learner forest of generalized random forests, Athey, Tibshirani and
Wager 2019); or, given a matrix of doubly robust scores, by an honest
regression forest of the effect scores (the doubly robust learner,
Kennedy 2023). Every row’s effect comes from forests grown without the
rows of its fold, so it can rank rows for
[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md),
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md),
[`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
and
[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md).
Also returns the average effect from AIPW scores, the scores and a
variable importance.

``` r

set.seed(1)
n <- 400
x <- matrix(rnorm(n * 3), n)
d <- rbinom(n, 1, 0.5)
y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
f <- cfrst(y, d, x, fold = rep(1:2, length.out = n), ntree = 50,
           m = x[, 1] + 0.5 * (1 + x[, 2]), ps = 0.5)
f
#> cfrst: causal forest, 400 rows in 2 folds
#> effects: 0.07349 0.24085 0.79490 1.46460 2.59528 (min, quartiles, max)
#>  term    est     se     lo    hi
#>   ate 0.9813 0.1163 0.7535 1.209
cor(f$tau, 1 + x[, 2])
#> [1] 0.8388915
```

### Honest causal tree

[`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md):
Grows a regression tree of the doubly robust effect scores G_i on
covariates with the honest criterion of Athey and Imbens (2016) on one
part of the rows (the training rows), and estimates the average effect
in each leaf, with a standard error and interval, from the other part
(the estimation rows) only. No row both places a split and estimates a
leaf’s effect, so the leaf estimates and their intervals are valid
conditional on the tree.

``` r

set.seed(1)
n <- 2000
x <- matrix(runif(n * 3), n)
d <- rbinom(n, 1, 0.5)
y <- x[, 1] + d * (x[, 2] > 0.5) + rnorm(n, sd = 0.5)
f <- ctrhon(x, y, d, m1 = 0, m0 = 0, ps = 0.5, depth = 2,
            minnode = 50)
f
#> ctrhon: honest causal tree, 1000 training and 1000 estimation rows, 4 leaves
#> x2 <= 0.5050743
#>   x2 <= 0.4195763
#>     effect -0.01615 (se 0.071, 450 estimation rows)
#>   x2 > 0.4195763
#>     effect 0.2752 (se 0.194, 74 estimation rows)
#> x2 > 0.5050743
#>   x2 <= 0.5572437
#>     effect 1.322 (se 0.357, 44 estimation rows)
#>   x2 > 0.5572437
#>     effect 1.053 (se 0.11, 432 estimation rows)
```

### Entropy balancing weights

[`ebwt()`](https://rootcoder007.github.io/crimlab/reference/ebwt.md):
Weights for the control units that make their weighted means (and, with
`mom`, their second and third moments) of the covariates `x` exactly
equal to those of the treated, as close as possible to base weights `q`
(uniform by default) in the Kullback-Leibler sense: a reweighting of a
comparison group (non-arrested, untreated beats, other courts) to look
like the treated group, with balance holding by construction rather than
by checking a propensity model. With `y`, the effect on the treated, the
treated mean less the weighted control mean.
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(`est = "ebal"`) gives the same estimate with first moments and a
bootstrap standard error; this function gives the weights themselves,
higher moments, base weights and the balance table, for use in any
weighted analysis.

``` r

set.seed(1)
x <- cbind(age = rnorm(300, 30, 8), prior = rpois(300, 2))
d <- rbinom(300, 1, plogis(-1 + 0.05 * (x[, 1] - 30) + 0.3 * x[, 2]))
y <- 2 * d + 0.1 * x[, 1] + x[, 2] + rnorm(300)
e <- ebwt(d, x, mom = 2, y = y)
e$bal
#>       var          m1         m0         m0w
#> 1     age   32.016324  28.968098   32.016324
#> 2   prior    2.335938   1.755814    2.335938
#> 3   age^2 1080.430766 897.293277 1080.430766
#> 4 prior^2    7.929688   4.674419    7.929688
e$att
#> [1] 2.276263
try(ebwt(d, cbind(x, again = x[, 1])))
#> Error : ebwt: the column `again` is collinear with those before it.
```

### Evidence factors: combine independent tests, with partial-rank factors

[`evfac()`](https://rootcoder007.github.io/crimlab/reference/evfac.md):
An observational study has evidence factors when it gives two or more
tests of the same null hypothesis of no effect that are independent
under that null and open to different biases: tannery workers against
controls and, among the workers, high against low exposure; a
treated-minus-control difference and its rise with dose.
[`evfac()`](https://rootcoder007.github.io/crimlab/reference/evfac.md)
combines the P-values (or the upper bounds on P-values of a sensitivity
analysis at chosen biases Gamma) of the factors by the truncated product
of Zaykin et al. (2002), Fisher’s method at `trunc = 1`, over every
combination of the biases given, and reads the result by closed testing
(Karmakar et al. 2019). Given `y`, blocks of individuals in ordered
groups, it first forms the factors itself: Renyi’s partial ranks, as
stratified Wilcoxon rank sum tests.

``` r

# two factors, each a sensitivity analysis at three biases
f <- evfac(list(c(`1` = 0.0001, `3` = 0.0136, `3.5` = 0.0304),
                c(`1` = 0.0022, `1.4` = 0.0214, `1.8` = 0.0781)),
           trunc = 0.1)
f$tab
#>                1         1.4          1.8
#> 1   2.975383e-06 0.000024074 7.774805e-05
#> 3   2.576655e-04 0.001844285 5.355709e-03
#> 3.5 5.221616e-04 0.003599228 1.006181e-02
# blocks of three: tannery, finishing, control
set.seed(1)
y <- cbind(e1 = rexp(30, 1 / 5), e2 = rexp(30, 1 / 3), c = rexp(30))
evfac(y = y)$fac
#>            fac stat mean  var         z            p
#> 1   c vs e1..c   42   60 20.0 -4.024922 2.849706e-05
#> 2 e2 vs e1..e2   38   45  7.5 -2.556039 5.293569e-03
try(evfac(c(0.2, 1.5)))
#> Error : evfac: `p` must be two or more P-values from 0 to 1.
```

``` r

plot(f)
```

![](causal-estimates_files/figure-html/evfac-plot-1.png)

### Parametric g-formula and g-estimation for a point treatment

[`gform()`](https://rootcoder007.github.io/crimlab/reference/gform.md):
Estimates the average causal effect of a 0/1 treatment `d` (an arrest, a
programme, a hot-spot patrol) on an outcome `y` adjusting for covariates
`x`, by two of Robins’s g-methods: the parametric g-formula (`"gform"`),
which fits a model of the outcome and averages its predictions with
everyone treated and with no one treated (standardisation); and
g-estimation of a linear structural nested mean model (`"gest"`), which
finds the effect that makes the treatment-free outcome unrelated to
treatment given `x`, using a model of the treatment. Standard errors by
the nonparametric bootstrap from a seed.

``` r

# Hernan and Robins Table 2.2: L, A, Y of 20 individuals
l <- rep(c(0, 1), c(8, 12))
a <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, rep(1, 9))
y <- c(0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0)
gform(y, a, l, fam = "binom", int = TRUE, reps = 50, seed = 1)$res
#>     par          est        se         lo        hi
#> 1   mu1 5.000000e-01 0.1383224  0.2288931 0.7711069
#> 2   mu0 5.000000e-01 0.1834410  0.1404623 0.8595377
#> 3  diff 2.220446e-16 0.2359182 -0.4623911 0.4623911
#> 4 ratio 1.000000e+00 1.2582803 -1.4661840 3.4661840
gform(y, a, l, est = "gest", reps = 50, seed = 1)$res
#>   par          est        se         lo        hi
#> 1 psi 1.469152e-13 0.2472208 -0.4845438 0.4845438
#> 2 ate 1.469152e-13 0.2472208 -0.4845438 0.4845438
set.seed(2)
x <- matrix(rnorm(300), 150)
d <- rbinom(150, 1, plogis(x[, 1]))
yy <- 1 + 2 * d + x[, 1] + rnorm(150)
gform(yy, d, x, reps = 50, seed = 3)$res
#>    par       est        se        lo       hi
#> 1  mu1 3.1316118 0.1768071 2.7850762 3.478147
#> 2  mu0 0.9377171 0.1610139 0.6221356 1.253299
#> 3 diff 2.1938947 0.1847970 1.8316991 2.556090
```

## Regression discontinuity

### Regression discontinuity by local polynomials

[`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md):
Estimates the jump at a cutoff in a running variable: the outcome’s
(sharp design) or its ratio to the jump in the treatment (fuzzy design),
by local-linear fits on either side with kernel weights, with the
bandwidth of Imbens and Kalyanaraman (2012) or one given, conventional
and robust intervals, clustered errors and placebo cutoffs. Carrillo,
Lopez-Luzuriaga and Malik (2018, equation 6, p. 8) use the sharp design
in space: crime counts by distance to a restriction border, a line on
each side, within a window.

``` r

set.seed(5)
d <- data.frame(r = runif(2000, -1, 1))
d$y <- 1 + 0.8 * d$r + 0.5 * (d$r >= 0) + rnorm(2000, 0, 0.3)
f <- rdloc(d, "y", "r")
f
#> rdloc: sharp regression discontinuity at 0, tri kernel, bandwidth 0.9542 (Imbens-Kalyanaraman); 964 + 947 rows within it
#>        method    est      se  stat         p     lo     hi
#>        robust 0.4699 0.04643 10.12 4.503e-24 0.3789 0.5609
#>  conventional 0.4777 0.03132 15.25 1.594e-52 0.4163 0.5391
plot(f)
```

![](causal-estimates_files/figure-html/rdloc-1.png)

``` r

# a given bandwidth, the uniform kernel and two placebo cutoffs
summary(rdloc(d, "y", "r", bw = "user", h = 0.3, kern = "uni",
              plac = c(-0.5, 0.5)))
#>         method       est         se     stat            p        lo        hi
#> 1       robust 0.5041150 0.07658803 6.582165 4.636466e-11 0.3540053 0.6542248
#> 2 conventional 0.4957812 0.05139418 9.646642 5.079158e-22 0.3950505 0.5965120
# fuzzy: treatment taken up more often above the cutoff
d$t <- as.numeric(runif(2000) < 0.2 + 0.6 * (d$r >= 0))
d$y2 <- 1 + 0.8 * d$r + 0.7 * d$t + rnorm(2000, 0, 0.3)
rdloc(d, "y2", "r", trt = "t")$coef
#>         method       est         se      stat            p        lo        hi
#> 1       robust 0.7215609 0.07371029  9.789147 1.253490e-22 0.5770914 0.8660304
#> 2 conventional 0.7069529 0.04956088 14.264332 3.650694e-46 0.6098153 0.8040904
```

### The density test of McCrary at a cutoff

[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md):
Tests whether the density of a running variable jumps at the cutoff,
which manipulation of the running variable would cause, by the two-step
estimator of McCrary (2008): a finely binned histogram, then
local-linear smoothing of the bin heights on each side with the triangle
kernel.

``` r

set.seed(6)
rddens(runif(3000, -1, 1))
#> rddens: McCrary density test at 0, 3000 rows, binsize 0.02105, bandwidth 0.484
#>     theta    se    stat     p      lo     hi    fl     fr
#>  -0.06265 0.115 -0.5447 0.586 -0.2881 0.1628 0.516 0.4846
# bunching just above the cutoff
r <- rddens(c(runif(3000, -1, 1), runif(300, 0, 0.1)))
r
#> rddens: McCrary density test at 0, 3300 rows, binsize 0.01901, bandwidth 0.3126
#>  theta     se  stat         p     lo    hi     fl    fr
#>  1.173 0.1196 9.805 1.073e-22 0.9383 1.407 0.4259 1.376
plot(r)
```

![](causal-estimates_files/figure-html/rddens-1.png)

## Mixed models

### Linear mixed model with a random intercept

[`hlmfit()`](https://rootcoder007.github.io/crimlab/reference/hlmfit.md):
Fits `y ~ x + (1 | group)` by restricted maximum likelihood, or by
maximum likelihood with `REML = FALSE`. One grouping factor and a random
intercept; random slopes are not implemented.

``` r

set.seed(1)
d <- data.frame(g = rep(1:10, each = 5), x = rnorm(50))
d$y <- 1 + 2 * d$x + rep(rnorm(10), each = 5) + rnorm(50, sd = 0.5)
hlmfit(y ~ x + (1 | g), d)
#> Linear mixed model with a random intercept (REML) 
#> groups 10, n 50, logLik -47.880
#> sd(group) 1.0374, residual 0.4441
#>             estimate       se
#> (Intercept) 1.227495 0.334113
#> x           1.950500 0.078432
```
