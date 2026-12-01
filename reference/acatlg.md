# The adjacent-category logit model

The adjacent-category logit compares each level of an ordered outcome
with the level just below it: \$\$\log\\P(y = j + 1) / P(y = j)\\ =
a_j + x'b_j, \quad j = 1, \dots, M - 1.\$\$ It is the model of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
with `fam = "acat"`, which gives the same estimates and standard errors;
here it is fitted by Newton's method, `fit` adds `bic`, and the result
has class `acatlg`.
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
by default instead compares all the levels above a cut with all those at
or below it, \\P(y \> j) = F(a_j + x'b_j)\\ (the cumulative logit). With
slopes free by threshold the two have as many parameters but answer
different questions. An adjacent-category slope is the change in the log
odds of one step up the scale, between two neighbouring levels only; a
cumulative slope is the change in the log odds of being above a cut at
all. Prefer the adjacent-category model when the question is about one
step of the scale (low to medium, medium to high), and when the slopes
are to vary by threshold: its probabilities are positive for every `x`,
where a cumulative model with free slopes can give a level a negative
probability. Prefer the cumulative model when the scale is a continuous
quantity cut into bands and the question is about a cut (Agresti 2010).
O'Connell and Laniyonu (2025) fit threshold-specific ordinal logits to
risk scores; their paper says only "ordinal logistic regression", but
the predicted probabilities it publishes follow from its coefficients
under the adjacent-category form, not the cumulative one.

## Usage

``` r
acatlg(data, y, x, par = NULL, lev = NULL, level = 0.95, maxit = 100)
```

## Arguments

- data:

  A data frame, one row per unit.

- y:

  The name of the ordered outcome column: an ordered factor or a factor
  (its levels in order), numbers (in increasing order) or text (with
  `lev`).

- x:

  The names of the covariate columns: numeric or logical, at least one.

- par:

  `NULL`, or the names of covariates in `x` held parallel (one slope for
  every threshold).

- lev:

  `NULL`, or the levels of the outcome from lowest to highest, each
  present in the data; needed for text.

- level:

  The confidence level of the Wald intervals: one number strictly
  between 0 and 1. Default `0.95`.

- maxit:

  The most Newton steps. Default `100`.

## Value

An object of class `acatlg`, a list laid out as
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)'s:
`coef` (`term`, `thr`, `est`, `se`, `z`, `p`, `lo`, `hi`), `wald`, `lr`,
`fit` (`loglik`, `aic`, `bic`, `iter`, `conv`), `vcov`, `lev`, `n`, and
`fam`, `"acat"`.

## Details

By default every covariate has its own slope at each threshold; a
covariate named in `par` keeps one slope for all of them, as in
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md).
The model is fitted by maximum likelihood with Newton's method (the
log-likelihood is concave): every intercept starts at the log of the
ratio of the counts of its two levels and every slope at 0, a step is
halved until the log-likelihood does not fall (at most 30 times), and
the steps stop when none moves a coefficient by more than \\10^{-10}
(1 + \|\theta\|)\\. Standard errors come from the inverse of the
information matrix. `wald` tests, for each free covariate, that its
slopes are equal at every threshold, \\W = (Cb)'(CVC')^{-1}(Cb)\\ on
\\M - 2\\ degrees of freedom with \\C\\ the differences of neighbouring
slopes; `lr` is the likelihood-ratio test of the fit against the model
with every slope held equal.

With all slopes free the model is the baseline-category logit
([`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html))
written in other coefficients: the log odds of level \\m\\ against level
1 is \\\sum\_{l \< m}(a_l + x'b_l)\\. A covariate that separates two
neighbouring levels has no finite estimate: its coefficient runs off
with a vast standard error and `conv` 0 (the steps have not settled
within `maxit`), or the fit is refused once the information matrix is
numerically singular.
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)'s
priors keep such estimates finite.

Errors: those of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
for `data`, `y`, `x`, `par` and `lev`; `level` outside (0, 1); `maxit`
not a whole number from 1 to 10000; an information matrix that is not
positive definite (collinear columns, or levels of `y` that the
covariates separate).

## Setting and notation

As in
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
with `fam = "acat"`: rows \\i\\, outcome levels \\1, \dots, M\\,
intercepts \\\alpha_j\\, slopes \\\beta_j\\, \\\ell\\ the log
likelihood.

## Assumptions

Independent rows and the adjacent-category logit with the stated
parallel slopes; Wald and likelihood-ratio inference is large-sample.

## References

Agresti, A. (2010). *Analysis of Ordinal Categorical Data* (2nd ed.).
Wiley.
[doi:10.1002/9780470594001](https://doi.org/10.1002/9780470594001)

O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
assessments in Canadian federal prison. *Race and Justice*, 15(3),
428-453.
[doi:10.1177/21533687231153993](https://doi.org/10.1177/21533687231153993)

## See also

[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
for the cumulative model;
[`goprob()`](https://rootcoder007.github.io/crimlab/reference/goprob.md)
for predicted probabilities;
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
for the Bayesian fit.

## Examples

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
