# Competing risks: cumulative incidence and Gray's test

When a spell can end in several ways (a case by plea, verdict or
withdrawal; a release by rearrest, failure to appear or disposition; a
placement by return, transfer or discharge), the share that has ended in
one way by time \\t\\ is that cause's cumulative incidence. One minus a
Kaplan-Meier curve that treats the other endings as censoring overstates
it, because it describes a world in which the other endings cannot
happen. `cmprk()` gives the Aalen-Johansen estimate for every cause, by
group, with its standard error and interval, and Gray's (1988) test that
a cause's cumulative incidence is the same in every group.

## Usage

``` r
cmprk(time, cause, grp = NULL, cens = 0, w = NULL, level = 0.95)

# S3 method for class 'cmprk'
plot(x, stack = FALSE, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- time:

  The time to the ending or to the end of observation: finite numbers
  from 0, none missing.

- cause:

  How each time ended: labels (numbers, text or a factor), `cens` where
  observation stopped before any ending; at least one ending.

- grp:

  `NULL` (one group, `all`, and no test), or the group of each time:
  labels.

- cens:

  The label of a censored time in `cause` (`"Pending"`, `"open"`): one
  value. Default `0`.

- w:

  `NULL` (each row one record) or the number of records each row stands
  for: positive numbers.

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

- x:

  A result of `cmprk()`.

- stack:

  `FALSE` (the default: one panel, the curve of each cause and one line
  type per group) or `TRUE` (the causes stacked as bands, one panel per
  group).

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours, one per cause.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

An object of class `cmprk`, a list: `cif`, one row per group, cause and
distinct time of the group (`grp`, `cause`, `time`, `nrisk`, `nevent`,
`cif`, `se`, `lo`, `hi`); `tot`, one row per group and cause (`grp`,
`cause`, `n`, `events`, `cif`, the incidence at the group's last time);
`test`, `NULL` for one group, otherwise one row per cause (`cause`,
`stat`, `df`, `p`); `n`, the records; and `level`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
draws the curve of each cause, one line type per group; with
`stack = TRUE` the causes are stacked in one panel per group.

## Setting and notation

Record \\i\\ has the time \\t_i\\ (`time`), the way it ended \\k_i\\
(`cause`; the label `cens` when observation stopped first), a count
\\w_i \> 0\\ (`w`, 1 when not given: the number of identical records the
row stands for) and a group. With \\T\\ the time of the ending and \\K\\
its cause, the estimand is the cumulative incidence function of cause
\\k\\ in a group, \$\$F_k(t) = P(T \le t,\\ K = k),\$\$ so that \\\sum_k
F_k(t) = 1 - S(t)\\ with \\S(t) = P(T \> t)\\. Within a group let
\\t\_{(1)} \< t\_{(2)} \< \dots\\ be the distinct times, \\n_j = \sum_i
w_i 1\\t_i \ge t\_{(j)}\\\\ the number at risk just before \\t\_{(j)}\\,
\\d\_{kj}\\ the (weighted) number of endings of cause \\k\\ at it and
\\d_j = \sum_k d\_{kj}\\.

## Estimator

The Aalen-Johansen estimator (Aalen and Johansen 1978) of the
competing-risks model is \$\$\begin{aligned} \hat S(t\_{(j)}) &=
\prod\_{l \le j} \Big(1 - \frac{d_l}{n_l}\Big), \\ \hat F_k(t) &=
\sum\_{t\_{(j)} \le t} \hat S(t\_{(j-1)})\\ \frac{d\_{kj}}{n_j},
\end{aligned}\$\$ with \\\hat S(t\_{(0)}) = 1\\: the all-cause
Kaplan-Meier estimate just before each time, times the share ending by
cause \\k\\ there. `cif` has one row per distinct time of the group
(times at which only censoring happened too) and cause.

## Variance and interval

Taking the endings at each time as multinomial given the number at risk
and applying the delta method to \\\hat F_k(t)\\ as a function of the
shares \\d\_{kj} / n_j\\ gives the Greenwood-type estimate
\$\$\begin{aligned} \widehat{\mathrm{var}}\\\hat F_k(t) =
\sum\_{t\_{(j)} \le t} \Big\[ &\\\hat F_k(t) - \hat F_k(t\_{(j)})\\^2
\frac{d_j}{n_j (n_j - d_j)} + \hat S(t\_{(j-1)})^2 \frac{d\_{kj} (n_j -
d\_{kj})}{n_j^3} \\ &- 2 \\\hat F_k(t) - \hat F_k(t\_{(j)})\\\\ \hat
S(t\_{(j-1)}) \frac{d\_{kj}}{n_j^2} \Big\], \end{aligned}\$\$ the first
term taken as 0 where \\n_j = d_j\\. `se` is its square root. It is the
variance
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
reports for its multi-state estimate on unweighted data;
`cmprsk::cuminc()` gives the same estimate with another variance
estimator (Aalen's), which differs a little in small samples. With one
cause it is Greenwood's variance of the Kaplan-Meier estimate. The
interval is symmetric on the scale \\\log(-\log F)\\, \$\$\hat
F^{\exp(\pm z\_{(1 + level)/2}\\ \mathrm{se} / (\hat F \log \hat
F))},\$\$ and is `NA` where the estimate is 0 or 1.

## Gray's test

For cause \\k\\ and groups \\g = 1, \dots, G\\, the null hypothesis is
that \\F\_{kg}\\ is the same function in every group, tested through the
hazard of the subdistribution \\dF_k / (1 - F_k)\\ (Gray 1988, with
weight 1: his \\\rho = 0\\). At each distinct time \\t\\ of all groups,
with \\n_g\\, \\d\_{kg}\\, the endings of other causes \\o_g\\, \\\hat
S_g\\ and \\\hat F\_{kg}\\ of group \\g\\ as above, \$\$\begin{aligned}
h_g &= \frac{n_g}{\hat S_g(t-)}, \\ R_g &= h_g \\1 - \hat F\_{kg}(t-)\\,
\\ D &= \sum_g d\_{kg}, \\ d\hat F^0 &= \frac{D}{\sum_g h_g}, \\
d\hat\Gamma &= \frac{d\hat F^0}{1 - \hat F^0(t-)}, \end{aligned}\$\$
\\\hat F^0\\ the running sum of \\d\hat F^0\\, the pooled estimate under
the null hypothesis (\\h_g = 0\\ once a group has nobody at risk). The
score of group \\g\\ is the endings of cause \\k\\ observed less those
expected were the subdistribution hazard common, \$\$z_g = \sum_t
\Big\\d\_{kg}(t) - R_g(t) \frac{D(t)}{\sum_l R_l(t)}\Big\\.\$\$ Its
covariance follows Gray's representation of the scores as integrals
against the martingales of the two kinds of ending in each group \\l\\;
with \$\$\begin{aligned} e\_{gl}(t) &= h_g \Big(1\\g = l\\ -
\frac{h_l}{\sum_m h_m}\Big), \\ c\_{gl}(t) &= \sum\_{u \> t}
e\_{gl}(u)\\ d\hat\Gamma(u), \\ b_l(t) &= 1 - \frac{1 - \hat
F^0(t)}{\hat S_l(t)}, \end{aligned}\$\$ (\\b_l = 0\\ where \\\hat S_l(t)
= 0\\) and the variances of the increments \$\$\begin{aligned}
v\_{1l}(t) &= \frac{d\hat F^0}{h_l}\\ \tau_l, \\ v\_{2l}(t) &=
\frac{\\1 - \hat F^0(t)\\^2\\ o_l}{(n_l - d_l)^2} \cdot \frac{n_l -
o_l}{\max(n_l - 1, 1)}, \end{aligned}\$\$ where \\d_l = d\_{kl} + o_l\\,
\\v\_{2l} = 0\\ when \\n_l = d_l\\, and the correction for tied endings
of cause \\k\\ is \\\tau_l = 1\\ when \\D \le 1\\ and otherwise \\\tau_l
= \max(m_l - D, 0) / (m_l - 1)\\ with \\m_l = \hat S_l(t-) \sum_g h_g\\
(0 when \\m_l \le 1\\), the covariance is \$\$V\_{gg'} = \sum_l \sum_t
\big\[(e\_{gl} + c\_{gl} b_l)(e\_{g'l} + c\_{g'l} b_l)\\ v\_{1l} +
c\_{gl}\\ c\_{g'l}\\ v\_{2l}\big\].\$\$ The statistic is \\z^\top V^{-1}
z\\ over the first \\G - 1\\ groups (it does not depend on which group
is left out), referred to the chi-square distribution on \\G - 1\\
degrees of freedom (asymptotic); `stat` is `NA` when \\V\\ is not
positive definite. The second term is how the endings from other causes
enter: they change who is still counted at risk in the subdistribution.
The finite-sample forms of \\b_l\\, \\v\_{1l}\\, \\v\_{2l}\\ and
\\\tau_l\\ are those of `cmprsk::cuminc()`, whose statistic this
reproduces with and without tied times; Gray (1988) gives the asymptotic
form. Without competing endings or censoring the score is that of the
log-rank test. A stratified test and other weights \\\rho\\ are not
offered.

## Algorithm

Closed form: one sort of the times per group, then cumulative sums; the
variance of the incidence uses the expansion of the squares into running
sums, of the order of the number of distinct times per cause. Gray's
test takes of the order of \\M G^2\\ operations per cause for \\M\\
distinct times.

## Assumptions

Censoring is unrelated to the time and the cause of the ending within a
group; the records are independent. `w` are counts, not sampling
weights. The cumulative incidence describes what happened, the
cause-specific hazard how fast: a group may have a lower incidence of
one ending only because another ending removes its members sooner. For
cause-specific hazards fit
[`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md)
with the other causes as censored. Regression on the subdistribution
hazard (Fine and Gray 1999) is not offered.

## Edge cases

Missing values are refused. Causes and groups are ordered by their
labels sorted in the C locale. Tied times are handled by the formulas
above (endings before censorings at a time). A cause with no ending in a
group has incidence 0 with standard error 0 there. Every time censored
is refused.

## Relation to other software

`cif` and `se` are `survival::survfit(Surv(time, factor(cause)) ~ grp)`
(`pstate`, `std.err`); the estimate is also `cmprsk::cuminc()`'s, and
`test` is its `Tests`.

## References

Aalen, O. O. and Johansen, S. (1978). An empirical transition matrix for
non-homogeneous Markov chains based on censored observations.
*Scandinavian Journal of Statistics*, 5(3), 141-150.

Gray, R. J. (1988). A class of K-sample tests for comparing the
cumulative incidence of a competing risk. *The Annals of Statistics*,
16(3), 1141-1154.
[doi:10.1214/aos/1176350951](https://doi.org/10.1214/aos/1176350951)

Kalbfleisch, J. D. and Prentice, R. L. (2002). *The Statistical Analysis
of Failure Time Data*, 2nd ed. Wiley, Hoboken, NJ.
[doi:10.1002/9781118032985](https://doi.org/10.1002/9781118032985)

Fine, J. P. and Gray, R. J. (1999). A proportional hazards model for the
subdistribution of a competing risk. *Journal of the American
Statistical Association*, 94(446), 496-509.
[doi:10.1080/01621459.1999.10474144](https://doi.org/10.1080/01621459.1999.10474144)

## See also

[`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md)
for one kind of ending,
[`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md)
for cause-specific hazards.

## Examples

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

par(op)
try(cmprk(c(1, 2), c("open", "open"), cens = "open"))
#> Error : cmprk: `cause` has no endings: every time is censored (open).
```
